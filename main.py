"""Vibration trend classification and onset estimation.

Reads one UTF-8 JSON line per case from a .in file in MAKEFUN_INPUT_DIR
(default /input) and writes one UTF-8 JSON line with exactly the keys
"label" and "onset_time" to the matching .out in MAKEFUN_OUTPUT_DIR
(default /output).  Stdlib only, deterministic, offline.

Method (all work in log space, which turns the multiplicative
amplitude changes into additive level shifts):
  1. Floor split: inactive-period floor readings are separated from the
     active ones by the largest log-gap below the active level
     reference (p75, or p90 when the series is strongly bimodal).
  2. Glitch flags: a reading far (log > ln 3) from *every* nearby
     reading is an isolated sensor glitch and is dropped.
  3. Rules A/B on the active readings -> insufficient_data.
  4. Level estimator: upper-cluster median -- split a bimodal set of
     log values at its largest log gap (>= ln 1.6, upper group >= 3
     readings unless the gap is >= ln 2) and take the upper group's
     median.  This tracks the high operating level through recurring
     levels, cycles and correlated noise.
  5. Detection: (a) a spike check on the level curve (a mid-series peak
     well above both the start and end levels); (b) a change scan of
     pre/post upper-cluster levels over 15-day windows (with a 7-day
     abruptness check for small steps); (c) an end-to-end departure
     (slow rises the scan misses); (d) a direct rule-C tail check for
     a departure confined to the last few readings.
  6. Onset: a discontinuous two-line changepoint fit on the 10-day
     windowed level curve, bias-corrected by +-5 days (the window
     smearing), averaged with a sustained 5-day fine scan when they
     agree; if the departure first appears right after a long gap and
     the level before the gap is at baseline, the onset is pulled back
     to the gap's start.  Spikes are localized from the readings
     directly (first elevated-reading cluster).
  7. Shape from the level curve: spike if the end level recovered most
     of the way from the readings-based peak (p90 of post-onset
     readings, robust to a glitch-inflated curve peak); rise if the
     level keeps growing between the early and late post-onset periods
     (or the transition is wide); else step.
  8. Confirmation (post-onset >= 7 readings spanning >= 14 days,
     pre-onset >= 4 spanning >= 7 days) else rule-C / insufficient
     logic for an unconfirmed tail departure.
"""
import bisect
import json
import math
import os
import statistics
import sys

LN16 = math.log(1.6)
LN2 = math.log(2.0)
LN3 = math.log(3.0)
LN4 = math.log(4.0)
WIN = 10.0  # level-curve window (days); smearing bias is WIN/2


def median(a):
    return statistics.median(a)


def pct(a, p):
    if not a:
        return None
    s = sorted(a)
    if len(s) == 1:
        return s[0]
    pos = p * (len(s) - 1)
    lo = int(pos)
    hi = min(lo + 1, len(s) - 1)
    frac = pos - lo
    return s[lo] * (1.0 - frac) + s[hi] * frac


def upper_level(lv):
    """Upper-cluster median of log values: split at the largest log gap
    (>= ln 1.6) and take the upper group's median; else the plain median."""
    if not lv:
        return None
    if len(lv) <= 2:
        return median(lv)
    s = sorted(lv)
    best_gap = 0.0
    best_i = -1
    for i in range(len(s) - 1):
        g = s[i + 1] - s[i]
        if g > best_gap:
            best_gap = g
            best_i = i
    if best_gap >= LN16 and (len(s) - best_i - 1 >= 3 or best_gap >= LN2):
        return median(s[best_i + 1:])
    return median(s)


# ---------------------------------------------------------------- floor split
def floor_split(t, values):
    n = len(values)
    if n == 0:
        return [False] * n, None
    srt = sorted(values)
    p75v = pct(srt, 0.75)
    p90v = pct(srt, 0.90)
    ref = p90v if (p75v and p90v and p90v > 3.0 * p75v) else p75v
    if not ref or ref <= 0:
        return [False] * n, ref
    logs = sorted(math.log(v) for v in values if v > 0)
    if len(logs) < 4:
        return [False] * n, ref
    ref_log = math.log(ref)
    best_gap = 0.0
    best_idx = -1
    for i in range(len(logs) - 1):
        if logs[i + 1] > ref_log:
            break
        g = logs[i + 1] - logs[i]
        if g > best_gap:
            best_gap = g
            best_idx = i
    thresh = None
    if best_gap >= LN4 and best_idx >= 0:
        gap_mid = math.exp((logs[best_idx] + logs[best_idx + 1]) / 2.0)
        thresh = min(gap_mid, 0.12 * ref)
    elif min(values) < 0.05 * ref:
        thresh = 0.10 * ref
    if thresh is None:
        return [False] * n, ref
    is_floor = [v < thresh for v in values]
    if not any(is_floor) or all(is_floor):
        return [False] * n, ref
    lower = [v for v, f in zip(values, is_floor) if f]
    upper = [v for v, f in zip(values, is_floor) if not f]
    lower_max = max(lower)
    upper_p75 = pct(sorted(upper), 0.75)
    ratio_ok = upper_p75 and (lower_max < 0.08 * upper_p75)
    if not ratio_ok:
        trans = sum(1 for i in range(1, n) if is_floor[i] != is_floor[i - 1])
        idx_floor = [i for i, f in enumerate(is_floor) if f]
        before = sum(1 for i in range(min(idx_floor)) if not is_floor[i])
        after = sum(1 for i in range(max(idx_floor) + 1, n)
                    if not is_floor[i])
        if trans < 3 and (before < 3 or after < 3):
            return [False] * n, ref
    return is_floor, ref


# ---------------------------------------------------------------- glitches
def glitch_flags(lv):
    n = len(lv)
    flags = [False] * n
    for i in range(n):
        lo = max(0, i - 5)
        hi = min(n, i + 6)
        neigh = [lv[j] for j in range(lo, hi) if j != i]
        if len(neigh) < 3:
            continue
        dmin = min(abs(lv[i] - x) for x in neigh)
        if dmin > LN3:
            flags[i] = True
    return flags


# ---------------------------------------------------------------- windows
def window_level(lv, lo_i, hi_i, cap=600):
    m = hi_i - lo_i
    if m <= 0:
        return None, 0
    if m > cap:
        step = m / float(cap)
        vals = [lv[lo_i + int(k * step)] for k in range(cap)]
    else:
        vals = lv[lo_i:hi_i]
    return upper_level(vals), m


def level_curve(ct, clv, t0, t1, win=WIN):
    span = t1 - t0
    step = max(0.5, span / 200.0)
    pts = []
    tau = t0 + step / 2.0
    while tau <= t1:
        a = bisect.bisect_left(ct, tau - win / 2.0)
        b = bisect.bisect_left(ct, tau + win / 2.0)
        lv, cnt = window_level(clv, a, b)
        if lv is not None and cnt >= 4:
            pts.append((tau, lv, cnt))
        tau += step
    return pts


def linfit(xs, ys, ws):
    sw = sum(ws)
    if sw <= 0 or len(xs) < 2:
        return None
    mx = sum(w * x for w, x in zip(ws, xs)) / sw
    my = sum(w * y for w, y in zip(ws, ys)) / sw
    sxx = sum(w * (x - mx) ** 2 for w, x in zip(ws, xs))
    if sxx <= 1e-12:
        return (my, 0.0)
    sxy = sum(w * (x - mx) * (y - my) for w, x, y in zip(ws, xs, ys))
    b = sxy / sxx
    return (my - b * mx, b)


def two_line_fit(pts, t_peak):
    """Discontinuous two-line fit; returns (tau, level_at_tau, s1, s2)."""
    fit = [p for p in pts if p[0] <= t_peak + 1e-9]
    if len(fit) < 8:
        fit = pts
    if len(fit) < 8:
        return None
    best = None
    for ci in range(4, len(fit) - 3):
        tau = fit[ci][0]
        pre, post = fit[:ci], fit[ci:]
        f1 = linfit([p[0] for p in pre], [p[1] for p in pre],
                    [p[2] for p in pre])
        f2 = linfit([p[0] for p in post], [p[1] for p in post],
                    [p[2] for p in post])
        if f1 is None or f2 is None:
            continue
        a1, s1 = f1
        a2, s2 = f2
        jump = (a2 + s2 * tau) - (a1 + s1 * tau)
        if jump < -0.05:
            continue
        sse = sum(p[2] * (p[1] - (a1 + s1 * p[0])) ** 2 for p in pre)
        sse += sum(p[2] * (p[1] - (a2 + s2 * p[0])) ** 2 for p in post)
        if best is None or sse < best[0]:
            best = (sse, tau, a1 + s1 * tau, s1, s2)
    if best is None:
        return None
    return (best[1], best[2], best[3], best[4])


def fine_scan(ct, clv, W=5.0, frac=0.6):
    """Small-window scan; earliest tau with a sustained elevated score.
    Returns (tau, smax) or (None, None)."""
    t0, t1 = ct[0], ct[-1]
    step = max(0.5, (t1 - t0) / 400.0)
    grid = []
    g = t0 + step
    while g < t1 - 1.0:
        grid.append(g)
        g += step

    def lvl(a, b):
        vals = clv[a:b]
        return upper_level(vals) if len(vals) >= 4 else None

    scores = []
    pres = []
    for tau in grid:
        a = bisect.bisect_left(ct, tau - W)
        b = bisect.bisect_left(ct, tau)
        c = bisect.bisect_left(ct, tau + W)
        pre, post = lvl(a, b), lvl(b, c)
        pres.append(pre)
        scores.append(None if (pre is None or post is None) else post - pre)
    valid = [(s, k) for k, s in enumerate(scores) if s is not None]
    if not valid:
        return None, None
    smax, _ = max(valid)
    for k, s in enumerate(scores):
        if s is None or s < frac * smax:
            continue
        tau = grid[k]
        a = bisect.bisect_left(ct, tau + 5.0)
        b = bisect.bisect_left(ct, tau + 15.0)
        late = lvl(a, b)
        if late is not None and pres[k] is not None \
                and late - pres[k] >= 0.5 * s:
            return tau, smax
    return None, None


def curve_levels(curve, t0, t1):
    """(start, end, peak, peak_time) levels from the curve."""
    span = t1 - t0
    start = [p[1] for p in curve if p[0] <= t0 + 0.15 * span]
    end = [p[1] for p in curve if p[0] >= t1 - 0.15 * span]
    ls = median(start) if start else curve[0][1]
    le = median(end) if end else curve[-1][1]
    pk = max(curve, key=lambda p: p[1])
    return ls, le, pk[1], pk[0]


def spike_localize(ct, clv, L0):
    """Localize a spike's onset from the readings: the first elevated
    reading cluster (log > L0 + 0.25), clustered over time gaps < 6 days.
    Returns (onset, peak_log) or None."""
    elev = [i for i in range(len(ct)) if clv[i] > L0 + 0.25]
    if len(elev) < 3:
        return None
    clusters = []
    cur = [elev[0]]
    for i in elev[1:]:
        if ct[i] - ct[cur[-1]] < 6.0:
            cur.append(i)
        else:
            clusters.append(cur)
            cur = [i]
    clusters.append(cur)
    best = None
    for cl in clusters:
        if len(cl) < 3:
            continue
        span = ct[cl[-1]] - ct[cl[0]]
        if span < 2.0:
            continue
        pk = max(clv[i] for i in cl)
        if best is None or pk > best[0]:
            best = (pk, cl)
    if best is None:
        return None
    _pk, cl = best
    first = cl[0]
    if first > 0:
        onset = (ct[first - 1] + ct[first]) / 2.0
    else:
        onset = ct[first]
    return onset, _pk


def shape_of(curve, tau_on, L0, t1, ct, clv):
    """Return (shape, Lend, Lmid, peak_est, width)."""
    P = t1 - tau_on
    if P <= 0:
        return "step_stable", None, None, None, None
    post_pts = [p for p in curve if p[0] >= tau_on - 1e-9]
    if not post_pts:
        return "step_stable", None, None, None, None
    end_pts = [p for p in post_pts if p[0] >= tau_on + 0.85 * P]
    Lend = median([p[1] for p in end_pts]) if end_pts else post_pts[-1][1]
    early_pts = [p for p in post_pts
                 if tau_on + 0.1 * P <= p[0] <= tau_on + 0.3 * P]
    if early_pts:
        Learly = median([p[1] for p in early_pts])
    else:
        Learly = post_pts[0][1]
    mid_pts = [p for p in post_pts
               if tau_on + 0.4 * P <= p[0] <= tau_on + 0.6 * P]
    if mid_pts:
        Lmid = median([p[1] for p in mid_pts])
    else:
        inner = post_pts[1:-1] if len(post_pts) > 2 else post_pts
        Lmid = median([p[1] for p in inner]) if inner else Lend
    # readings-based peak (robust to a glitch-inflated curve peak)
    a = bisect.bisect_left(ct, tau_on)
    b = bisect.bisect_left(ct, min(t1, tau_on + 20.0))
    peak_est = pct(sorted(clv[a:b]), 0.90) if b - a >= 3 else None
    if peak_est is None:
        peak_est = max(p[1] for p in post_pts)
    D = Lend - L0
    width = None
    if D > 0.15:
        t20 = t80 = None
        for p in curve:
            if p[0] < tau_on - 5.0:
                continue
            if t20 is None and p[1] >= L0 + 0.2 * D:
                t20 = p[0]
            if t20 is not None and t80 is None and p[1] >= L0 + 0.8 * D:
                t80 = p[0]
                break
        if t20 is not None and t80 is not None:
            width = t80 - t20
    # spike: peak well above both the pre level and the end level, with
    # a genuine multi-reading, multi-day elevation
    if (peak_est - L0) > 0.35 and (peak_est - Lend) > 0.25 \
            and (Lend - L0) < 0.45 * (peak_est - L0):
        elev = [i for i in range(len(ct))
                if ct[i] >= tau_on
                and clv[i] > L0 + 0.35 * (peak_est - L0)]
        if elev:
            espan = ct[elev[-1]] - ct[elev[0]]
            if len(elev) >= 3 and espan >= 2.0:
                return "spike_recovery", Lend, Lmid, peak_est, width
    if (Lend - Learly) > 0.18 and (Lend - Lmid) > 0.08:
        return "sustained_rise", Lend, Lmid, peak_est, width
    if width is not None and width > 0.5 * P and (Lend - Lmid) > 0.05:
        return "sustained_rise", Lend, Lmid, peak_est, width
    return "step_stable", Lend, Lmid, peak_est, width


def localize_onset(curve, ct, clv, t0, t1):
    """Two-line fit + smearing correction + fine scan average.
    Returns (tau_on, L0, shape) or None."""
    lmax = max(p[1] for p in curve)
    t_peak = t1
    for p in reversed(curve):
        if p[1] >= lmax - 0.03:
            t_peak = p[0]
            break
    fit = two_line_fit(curve, t_peak)
    if fit is None:
        return None
    tau_fit, L0, _s1, _s2 = fit
    shp, _Le, _Lm, _lp, _w = shape_of(curve, tau_fit, L0, t1, ct, clv)
    tau1 = tau_fit - WIN / 2.0 if shp == "sustained_rise" \
        else tau_fit + WIN / 2.0
    tau2, smax2 = fine_scan(ct, clv)
    _Le = curve[-1][1]
    if tau2 is not None and smax2 is not None \
            and smax2 >= 0.30 * max(0.0, _Le - L0) \
            and abs(tau1 - tau2) <= 10.0:
        tau_on = (tau1 + tau2) / 2.0
    else:
        tau_on = tau1
    # gap adjustment: if the departure first appears right after a long
    # gap, the onset may sit at/before the gap's start
    tau_on = _gap_adjust(ct, tau_on, curve, L0)
    return max(t0, min(t1, tau_on)), L0, shp


def _gap_adjust(ct, tau_on, curve, L0):
    """If a long inactive gap ends just before tau_on, the level just
    before the gap is at baseline, AND the level right after the gap is
    already elevated, the onset is hidden inside the gap: pull it back
    to the gap start (the left bracket of the onset's tolerance window).
    If the level after the gap is still at baseline, the onset is after
    the gap and nothing is adjusted."""
    if len(ct) < 3:
        return tau_on
    gaps = []
    for i in range(1, len(ct)):
        if ct[i] - ct[i - 1] > 8.0:
            gaps.append((ct[i - 1], ct[i]))
    for g0, g1 in gaps:
        if g1 <= tau_on + 2.0 and g1 >= tau_on - 15.0:
            pre = [p[1] for p in curve if g0 - 6.0 <= p[0] <= g0]
            post = [p[1] for p in curve if g1 <= p[0] <= g1 + 4.0]
            if pre and post and median(pre) < L0 + 0.10 \
                    and median(post) > L0 + 0.12:
                return g0
    return tau_on


def solve(t, v):
    # Defensive: the brief guarantees equal lengths; never crash on a
    # malformed case, just work with the paired prefix.
    n = min(len(t), len(v))
    t, v = t[:n], v[:n]
    if n == 0:
        return "insufficient_data", None
    is_floor, _ref = floor_split(t, v)
    act_idx = [i for i in range(n) if not is_floor[i]]
    if not act_idx:
        return "insufficient_data", None
    at = [t[i] for i in act_idx]
    av = [v[i] for i in act_idx]
    alv = [math.log(x) if x > 0 else math.log(1e-12) for x in av]
    na = len(at)
    if na < 15:
        return "insufficient_data", None
    if at[-1] - at[0] < 14.0:
        return "insufficient_data", None
    gl = glitch_flags(alv)
    ct = [at[i] for i in range(na) if not gl[i]]
    clv = [alv[i] for i in range(na) if not gl[i]]
    if len(ct) < 10:
        ct, clv = at, alv
    t0, t1 = at[0], at[-1]
    span = t1 - t0

    curve = level_curve(ct, clv, t0, t1)
    if len(curve) < 8:
        return "no_change", None
    ls, le, lpeak, t_peak = curve_levels(curve, t0, t1)

    # ---- (a) spike check on the curve ------------------------------------
    # a mid-series peak well above both the start and end levels
    if (lpeak - max(ls, le)) > 0.45:
        sl = spike_localize(ct, clv, ls)
        if sl is not None:
            tau_on, _pk = sl
            shp, _Le, _Lm, _lp, _w = shape_of(curve, tau_on, ls, t1, ct, clv)
            if shp == "spike_recovery":
                if _confirmed(at, tau_on):
                    return "spike_recovery", tau_on
                return _tail_or_insufficient(at, alv, gl, tau_on, ls)
            # fall through to the general path if it is not a spike

    # ---- (b) change scan (15-day windows) ---------------------------------
    W = 15.0
    step = max(0.5, span / 400.0)
    grid = []
    g = t0 + step
    while g < t1 - 1.0:
        grid.append(g)
        g += step

    def scan(win, min_n=5):
        out = []
        for tau in grid:
            a = bisect.bisect_left(ct, tau - win)
            b = bisect.bisect_left(ct, tau)
            c = bisect.bisect_left(ct, tau + win)
            pre, npc = window_level(clv, a, b)
            post, nqc = window_level(clv, b, c)
            if pre is None or post is None or npc < min_n or nqc < min_n:
                out.append(None)
            else:
                out.append(post - pre)
        return out

    change = False
    if grid:
        scores = scan(W)
        scores_s = scan(7.0, min_n=4)
        valid = [(s, i) for i, s in enumerate(scores) if s is not None]
        if valid:
            smax, imax = max(valid)
            s_short = scores_s[imax]
            abrupt = s_short is not None and s_short >= 0.55 * smax
            if smax >= 0.25 or (smax >= 0.13 and abrupt):
                change = True
    # ---- (c) end-to-end departure (slow rises) ----------------------------
    if not change and (le - ls) >= 0.35:
        change = True
    if not change:
        if rule_c_tail(at, alv, gl):
            return "insufficient_data", None
        return "no_change", None

    loc = localize_onset(curve, ct, clv, t0, t1)
    if loc is None:
        return "no_change", None
    tau_on, L0, _shp = loc
    sl = spike_localize(ct, clv, L0)
    if sl is not None:
        s_on, _spk = sl
        shp_s, _Le, _Lm, _lp, _w = shape_of(curve, s_on, L0, t1, ct, clv)
        if shp_s == "spike_recovery" and _confirmed(at, s_on):
            return "spike_recovery", s_on
    if not _confirmed(at, tau_on):
        return _tail_or_insufficient(at, alv, gl, tau_on, L0)
    shp, _Le, _Lm, _lp, _w = shape_of(curve, tau_on, L0, t1, ct, clv)
    return shp, tau_on


def rule_c_tail(at, alv, gl):
    """Rule C: a clear upward departure only at the very end, with 2-5
    elevated active readings, and less than 7 days from the last active
    timestamp to the midpoint between the last pre-departure active
    timestamp and the first elevated tail timestamp."""
    n = len(at)
    if n < 15:
        return False
    t1 = at[-1]
    # baseline from the readings before the last 6 days
    base = [alv[i] for i in range(n)
            if at[i] < t1 - 6.0 and not gl[i]]
    if len(base) < 10:
        return False
    L0 = median(base)
    tail = [i for i in range(n) if at[i] >= t1 - 6.0 and not gl[i]]
    if len(tail) < 2:
        return False
    elev = [i for i in tail if alv[i] > L0 + 0.30]
    if not (2 <= len(elev) <= 5):
        return False
    if alv[tail[-1]] <= L0 + 0.30:
        return False  # the last reading must be elevated
    pre = [i for i in range(n) if at[i] < at[elev[0]] and not gl[i]]
    if not pre:
        return False
    mid = (at[pre[-1]] + at[elev[0]]) / 2.0
    return (t1 - mid) < 7.0


def _confirmed(at, tau_on):
    post_idx = [i for i in range(len(at)) if at[i] >= tau_on]
    pre_idx = [i for i in range(len(at)) if at[i] < tau_on]
    n_post = len(post_idx)
    post_span = (at[post_idx[-1]] - at[post_idx[0]]) if n_post else 0.0
    n_pre = len(pre_idx)
    pre_span = (at[pre_idx[-1]] - at[pre_idx[0]]) if n_pre > 1 else 0.0
    return n_post >= 7 and post_span >= 14.0 and n_pre >= 4 \
        and pre_span >= 7.0


def _tail_or_insufficient(at, alv, gl, tau_on, L0):
    elev = [i for i in range(len(at))
            if at[i] >= tau_on and not gl[i] and alv[i] > L0 + 0.15]
    if not elev:
        return "no_change", None
    if alv[-1] < L0 + 0.10 and len(elev) <= 5:
        return "no_change", None
    return "insufficient_data", None


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    args = sys.argv[1:]
    cases = []
    if args:
        for p in args:
            stem = os.path.splitext(os.path.basename(p))[0]
            cases.append((p, os.path.join(out_dir, stem + ".out")))
    else:
        for name in sorted(os.listdir(in_dir)):
            if name.endswith(".in"):
                stem = name[:-3]
                cases.append((os.path.join(in_dir, name),
                              os.path.join(out_dir, stem + ".out")))
    for in_path, out_path in cases:
        with open(in_path, "r", encoding="utf-8") as fh:
            data = json.load(fh)
        label, onset = solve(data["timestamps"], data["values"])
        os.makedirs(os.path.dirname(out_path) or ".", exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as fh:
            if onset is None:
                fh.write(json.dumps({"label": label, "onset_time": None}) + "\n")
            else:
                fh.write(json.dumps({"label": label,
                                     "onset_time": round(float(onset), 4)}) + "\n")


if __name__ == "__main__":
    main()
