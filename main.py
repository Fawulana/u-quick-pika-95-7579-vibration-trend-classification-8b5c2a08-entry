from bisect import*
from math import*
import os
from statistics import median as m
from json import*
l=bisect_left

def U(a):
 s=sorted(a);i=max(range(len(s)-1),key=lambda j:s[j+1]-s[j]);return m(s[i+1:])if s[i+1]-s[i]>=log(1.45)else m(s)
def solve(t,v):
 lv=[log(x or 1e-12)for x in v]
 s=sorted(lv)
 if len(s)>3 and s[(i:=max(range(len(s)-3),key=lambda j:s[j+1]-s[j]))+1]-s[i]>=log(4):
  h=(s[i]+s[i+1])/2;at,al=zip(*[p for p in zip(t,lv)if p[1]>h])
 else:at,al=t,lv
 if len(at)<15 or at[-1]-at[0]<14:return"insufficient_data",None
 K=[k for k in range(len(al))if any(abs(al[k]-x)<=log(3)for x in al[max(0,k-3):k]+al[k+1:k+4])]
 ct,cl=([at[k]for k in K],[al[k]for k in K])if K[9:]else(at,al)
 t0,t1=ct[0],ct[-1];e=t1-t0;k=max(3,len(cl)//5)
 L0=U(cl[:k]);L1=U(cl[-k:]);D=L1-L0
 st=max(.5,e/200);C=[];q=t0+st/2
 while q<=t1:
  if(u:=U(w[::len(w)//400+1])if(w:=cl[l(ct,q-5):l(ct,q+5)])[2:]else None)is not None:C.append((q,u))
  q+=st
 if not C[7:]:return"no_change",None
 C=[(p[0],m(y for x,y in C[max(0,i-2):i+3]))for i,p in enumerate(C)]
 def M(a,b):w=[y for x,y in C if a<=x<b];return m(w)if w[1:]else None
 S2=max(-9,*[a-b for x,y in C if(a:=M(x,x+5))is not None and(b:=M(x-5,x))is not None])
 def Y(z):
  for x,y in C:
   if y>=z:
    w=M(x,x+10)
    if w is not None and w>=z:return x
  for x,y in C:
   if y>=z:return x
 if max(y for x,y in C)-max(L0,L1)>.3:
  e=[i for i,v in enumerate(cl)if v>L0+.25]
  if e[2:]:
   c=[[e[0]]]
   for i in e[1:]:c[-1].append(i)if ct[i]-ct[c[-1][-1]]<6 else c.append([i])
   g=max((g for g in c if g[2:]and ct[g[-1]]-ct[g[0]]>=2),key=lambda g:max(cl[i]for i in g),default=0)
   if g:
    o=ct[g[0]]if g[0]<1 else(ct[g[0]-1]+ct[g[0]])/2
    if(p:=(lambda w:w[9*~-len(w)//10]if w[2:]else None)(sorted(cl[l(ct,o):l(ct,min(t1,o+20))])))is not None and p-L0>.35 and p-L1>.25 and D<.45*(p-L0)and(e:=[j for j in range(l(ct,o),len(ct))if cl[j]>L0+.35*(p-L0)])and e[2:]and ct[e[-1]]-ct[e[0]]>=2 and 5<(j:=l(at,o))<len(at)-6 and at[j-1]-at[0]>=10 and at[-1]-at[j]>=14:return"spike_recovery",o
 if D<.13 and S2<.25:
  j=l(at,at[-1]-6)if at[14:]else 0
  if j<10:return"no_change",None
  L=U(al[:j]);e=[i for i in range(j,len(at))if al[i]>L+.3]
  return("insufficient_data",None)if 1<len(e)<6 and al[-1]>L+.3 and at[-1]-(at[e[0]-1]+at[e[0]])/2<7 else("no_change",None)
 if(c:=Y(L0+.2*D))is None:return"no_change",None
 w=Y(L0+.8*D);o=c
 if D>=.37 and(w is None or w-c<=10)and(n:=l(ct,c+5)-l(ct,c-5))>6:o=c+5-30/n
 if w is not None and w-c>10 and(q:=[p for p in C if c-5<=p[0]<=c+5])[2:]:
  n=len(q);sx=sum(x for x,y in q);sy=sum(y for x,y in q);dn=sum(x*x for x,y in q)-sx*sx/n;sl=(sum(x*y for x,y in q)-sx*sy/n)/dn if dn>1e-9 else 0
  if sl>.01:o=c-min(15,.2*D/sl)
 o=max(t0,min(t1,o))
 if not(5<(j:=l(at,o))<len(at)-6 and at[j-1]-at[0]>=10 and at[-1]-at[j]>=14):return("insufficient_data",None)if al[-1]>L0+.1 else("no_change",None)
 if(p:=(lambda w:w[9*~-len(w)//10]if w[2:]else None)(sorted(cl[l(ct,o):l(ct,min(t1,o+20))])))is not None and p-L0>.35 and p-L1>.25 and D<.45*(p-L0)and(e:=[j for j in range(l(ct,o),len(ct))if cl[j]>L0+.35*(p-L0)])and e[2:]and ct[e[-1]]-ct[e[0]]>=2:return"spike_recovery",o
 e=t1-o
 if(L:=U(w[::len(w)//200+1])if(w:=cl[l(ct,o+.1*e):l(ct,o+.3*e)])[2:]else None)is None:L=U(w[::len(w)//200+1])if(w:=cl[l(ct,o):l(ct,o+.3*e)])[2:]else None
 return("sustained_rise",o)if L is not None and L1-L>max(.15,.25*D)else("step_stable",o)
i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
for f in os.listdir(i):
 if".in"in f:
  d=load(open(i+"/"+f));a,b=solve(*d.values())
  dump({"label":a,"onset_time":b and round(b,4)},open(o+"/"+f[:-3]+".out","w"))
