from bisect import*
from math import log
from statistics import median as m
import json,os
l=bisect_left;r=bisect_right
def X(a,n):
 return max(range(len(a)-n),key=lambda i:a[i+1]-a[i])
def U(a):
 if not a:return
 s=sorted(a)
 g=0;i=0
 for j in range(len(s)-1):
  d=s[j+1]-s[j]
  if d>g:g=d;i=j
 return m(s[i+1:])if g>=log(29)-log(20)else m(s)
def W(a,b,x,y,c=200):
 lo=l(a,x);hi=l(a,y)
 w=b[lo:hi]
 if len(w)<3:return
 h=len(w)//c+1
 return U(w[::h])
def F(a,t):
 j=l(a,t)
 return j>5 and len(a)-j>6 and a[j-1]-a[0]>=10 and a[-1]-a[j]>=14
def R(a,b):
 n=len(a)
 if n<15:return 0
 j=l(a,a[-1]-6)
 if j<10:return 0
 L=U(b[:j]);e=[i for i in range(j,n)if b[i]>L+.3]
 if not 2<=len(e)<=5 or b[-1]<=L+.3 or not e[0]:return 0
 return a[-1]-(a[e[0]-1]+a[e[0]])/2<7
def solve(t,v):
 lv=[log(x)if x>0 else-27.6 for x in v]
 s=sorted(lv)
 if len(s)>3 and s[(i:=X(s,3))+1]-s[i]>=log(4):
  h=(s[i]+s[i+1])/2;at=[x for x,y in zip(t,lv)if y>h];al=[y for x,y in zip(t,lv)if y>h]
 else:at,al=t,lv
 if len(at)<15 or at[-1]-at[0]<14:return"insufficient_data",None
 K=[]
 for k in range(len(al)):
  b=al[max(0,k-3):k]+al[k+1:k+4]
  if len(b)>2 and all(abs(al[k]-x)>log(3)for x in b):continue
  K.append(k)
 ct,cl=([at[k]for k in K],[al[k]for k in K])if len(K)>9 else(at,al)
 t0,t1=ct[0],ct[-1];e=t1-t0;k=max(3,len(cl)//5)
 L0=U(cl[:k]);L1=U(cl[-k:]);D=L1-L0
 st=max(.5,e/200);C=[];q=t0+st/2
 while q<=t1:
  u=W(ct,cl,q-5,q+5,400)
  if u is not None:C.append((q,u))
  q+=st
 if len(C)<8:return"no_change",None
 C=[(p[0],m([y for x,y in C[max(0,i-2):i+3]]))for i,p in enumerate(C)]
 pk=max(y for x,y in C)
 def M(a,b):
  w=[y for x,y in C if a<=x<b];return m(w)if len(w)>1 else None
 S2=-9
 for x,y in C:
  a=M(x,x+5);b=M(x-5,x)
  if a is not None and b is not None and a-b>S2:S2=a-b
 def Y(z):
  for x,y in C:
   if y>=z:
    w=M(x,x+10)
    if w is not None and w>=z:return x
  for x,y in C:
   if y>=z:return x
 def K2(o):
  w=sorted(cl[l(ct,o):l(ct,min(t1,o+20))]);return w[int(.9*(len(w)-1))]if len(w)>2 else None
 def Q():
  e=[i for i,v in enumerate(cl)if v>L0+.25]
  if len(e)<3:return
  c=[[e[0]]]
  for i in e[1:]:
   if ct[i]-ct[c[-1][-1]]<6:c[-1].append(i)
   else:c.append([i])
  b=None
  for g in c:
   if len(g)<3 or ct[g[-1]]-ct[g[0]]<2:continue
   p=max(cl[i]for i in g)
   if b is None or p>b[0]:b=(p,g)
  if b is None:return
  f=b[1][0]
  return ct[f]if f==0 else(ct[f-1]+ct[f])/2
 def O(o,p):
  if p is None or p-L0<=.35 or p-L1<=.25 or L1-L0>=.45*(p-L0):return 0
  e=[j for j in range(l(ct,o),len(ct))if cl[j]>L0+.35*(p-L0)]
  return len(e)>2 and ct[e[-1]]-ct[e[0]]>=2
 if pk-max(L0,L1)>.3:
  o=Q()
  if o is not None:
   p=K2(o)
   if O(o,p)and F(at,o):return"spike_recovery",o
 if D<.13 and S2<.25:return("insufficient_data",None)if R(at,al)else("no_change",None)
 c=Y(L0+.2*D)
 if c is None:return"no_change",None
 w=Y(L0+.8*D);o=c
 if D>=.37 and(w is None or w-c<=10):
  lo=l(ct,c-5);hi=r(ct,c+5)
  n=hi-lo
  if n>6:o=c+5-30/n
 if w is not None and w-c>10:
  q=[p for p in C if c-5<=p[0]<=c+5]
  if len(q)>2:
   mx=sum(p[0]for p in q)/len(q);my=sum(p[1]for p in q)/len(q)
   dn=sum((p[0]-mx)**2 for p in q)
   sl=sum((p[0]-mx)*(p[1]-my)for p in q)/dn if dn>1e-9 else 0
   if sl>.01:o=c-min(15,.2*D/sl)
 o=max(t0,min(t1,o))
 if not F(at,o):return("insufficient_data",None)if al[-1]>L0+.1 else("no_change",None)
 p=K2(o)
 if O(o,p):return"spike_recovery",o
 e=t1-o;L=W(ct,cl,o+.1*e,o+.3*e)
 if L is None:L=W(ct,cl,o,o+.3*e)
 return("sustained_rise",o)if L is not None and L1-L>max(.15,.25*D)else("step_stable",o)
def main():
 i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
 os.makedirs(o,exist_ok=True)
 for f in sorted(os.listdir(i)):
  if f.endswith(".in"):
   d=json.load(open(os.path.join(i,f)))
   a,b=solve(d["timestamps"],d["values"])
   open(os.path.join(o,f[:-3]+".out"),"w").write(json.dumps({"label":a,"onset_time":b and round(b,4)})+"\n")
if __name__=="__main__":main()
