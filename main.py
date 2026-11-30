from json import*
from math import*
from statistics import*
from bisect import*
import os
def U(x):s=sorted(x);g=max(range(1,len(s)),key=lambda j:s[j]-s[j-1],default=0);return median(s[g:]if s[g+1:]and s[g]-s[g-1]>=.37 else s)
def V(t,v):
 x=[log(y or 1e-12)for y in v];s=sorted(x);g=max(range(1,len(s)),key=lambda j:s[j]-s[j-1],default=0)
 if s[g]-s[g-1]>=1.39:
  t,x=map(list,zip(*[(a,b)for a,b in zip(t,x)if b>(s[g-1]+s[g])/2]))
 n=len(x)
 if n<15 or t[-1]-t[0]<14:return('insufficient_data',None)
 k=n//5;A=U(x[:k]);B=U(x[-k:]);D=B-A
 e=max(.5,(t[-1]-t[0])/200);C=[];q=t[0]+e/2
 while q<=t[-1]:w=x[bisect_left(t,q-5):bisect_left(t,q+5)];w and C.append((q,U(w[::len(w)//400+1])));q+=e
 Y=lambda z:next((a for a,y in C if y>=z and len(w:=[b for q,b in C if a<=q<a+10])>1 and median(w)>=z),next((a for a,y in C if y>=z),None))
 def O(c):
  w=Y(A+.8*D)
  if w is None or w-c<=10:
   n=bisect_left(t,c+5)-bisect_left(t,c-5);return c+5-30/n if n>6 else c
  if len(q:=[p for p in C if abs(p[0]-c)<=5])>2 and(s:=linear_regression(*zip(*q))[0])>.01:return c-min(15,.2*D/s)
  return c
 def K(o):
  j=bisect_left(t,o);return 5<j<n-6 and t[j-1]-t[0]>=10 and t[-1]-t[j]>=14
 def H(o):
  if len(w:=sorted(x[bisect_left(t,o):bisect_left(t,o+20)]))<3:return 0
  p=w[9*~-len(w)//10]
  return p if len(f:=[a for a,b in zip(t,x)if a>=o and b>A+.35*(p-A)])>2 and f[-1]-f[0]>=2 and p-A>.35 and p-B>.25 and D<.45*(p-A)else 0
 if max(y for _,y in C)-max(A,B)>.3:
  c=Y(A+.25*(max(y for _,y in C)-A))
  if c is not None:
   o=O(c)
   if H(o):
    if K(o):return'spike_recovery',o
    return('insufficient_data',None)if x[-1]>A+.1 else('no_change',None)
 if D<.13:
  j=bisect_left(t,t[-1]-6)
  if j>=10:
   L=U(x[:j])
   if 1<len(f:=[i for i in range(j,n)if x[i]>L+.3])<6 and x[-1]>L+.3 and t[-1]-(t[f[0]-1]+t[f[0]])/2<7:return('insufficient_data',None)
  return('no_change',None)
 c=Y(A+.2*D)
 if c is None:return('no_change',None)
 o=O(c)
 if not K(o):return('insufficient_data',None)if x[-1]>A+.1 else('no_change',None)
 if H(o):return'spike_recovery',o
 e=t[-1]-o;y=x[bisect_left(t,o+.1*e):bisect_left(t,o+.3*e)];L=U(y)if y[2:]else B
 return('sustained_rise',o)if B-L>max(.15,.25*D)else('step_stable',o)
i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
for f in os.listdir(i):
 if".in"in f:
  d=load(open(i+"/"+f));a,b=V(*d.values());dump({"label":a,"onset_time":b},open(o+"/"+f[:-2]+"out","w"))