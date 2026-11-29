from json import*
import math
from statistics import*
from bisect import*
import os
l=bisect_left
def G(a):return max(range(len(a)-1),key=lambda j:a[j+1]-a[j],default=0)
def U(a):s=sorted(a);i=G(s);return median(s[i+1:]if s[i+2:]and s[i+1]-s[i]>=.37 else s)
def V(t,v):
 x=[math.log(y or 1e-12)for y in v]
 s=sorted(x);g=G(s)
 if s[g+1]-s[g]>=1.39:
  p=[(a,b)for a,b in zip(t,x)if b>(s[g]+s[g+1])/2];t,x=map(list,zip(*p))
 n=len(x)
 if n<15 or t[-1]-t[0]<14:return'insufficient_data',None
 k=n//5;L0=U(x[:k]);L1=U(x[-k:]);D=L1-L0
 st=max(.5,(t[-1]-t[0])/200);C=[];q=t[0]+st/2
 while q<=t[-1]:w=x[l(t,q-5):l(t,q+5)];w and C.append((q,U(w[::len(w)//400+1])));q+=st
 Y=lambda z:next((a for a,y in C if y>=z and len(w:=[b for q,b in C if a<=q<a+10])>1 and median(w)>=z),next((a for a,y in C if y>=z),None))
 def O(c):
  w=Y(L0+.8*D)
  if w is not None and w-c>10:
   q=[p for p in C if abs(p[0]-c)<=5]
   if len(q)>2:
    s=linear_regression(*zip(*q))[0]
    if s>.01:return c-min(15,.2*D/s)
   return c
  n=l(t,c+5)-l(t,c-5);return c+5-30/n if n>6 else c
 def K(o):
  j=l(t,o);return 5<j<n-6 and t[j-1]-t[0]>=10 and t[-1]-t[j]>=14
 def F():return('insufficient_data',None)if x[-1]>L0+.1 else('no_change',None)
 def H(o):
  w=sorted(x[l(t,o):l(t,o+20)])
  if len(w)<3:return 0
  p=w[9*(len(w)-1)//10];f=[a for a,b in zip(t,x)if a>=o and b>L0+.35*(p-L0)]
  return p if p-L0>.35 and p-L1>.25 and D<.45*(p-L0) and len(f)>2 and f[-1]-f[0]>=2 else 0
 if max(y for _,y in C)-max(L0,L1)>.3:
  c=Y(L0+.25*(max(y for _,y in C)-L0))
  if c is not None:
   o=O(c)
   if H(o):
    if K(o):return'spike_recovery',o
    return F()
 if D<.13:
  j=l(t,t[-1]-6)
  if j>=10:
   L=U(x[:j]);f=[i for i in range(j,n)if x[i]>L+.3]
   if 1<len(f)<6 and x[-1]>L+.3 and t[-1]-(t[f[0]-1]+t[f[0]])/2<7:return'insufficient_data',None
  return'no_change',None
 c=Y(L0+.2*D)
 if c is None:return'no_change',None
 o=O(c)
 if not K(o):return F()
 if H(o):return'spike_recovery',o
 e=t[-1]-o;y=x[l(t,o+.1*e):l(t,o+.3*e)];L=U(y)if y[2:]else L1
 return('sustained_rise',o)if L1-L>max(.15,.25*D)else('step_stable',o)
i=os.getenv("MAKEFUN_INPUT_DIR","/input");o=os.getenv("MAKEFUN_OUTPUT_DIR","/output")
for f in os.listdir(i):
 if".in"in f:d=load(open(i+"/"+f));a,b=V(*d.values());dump({"label":a,"onset_time":b},open(o+"/"+f[:-2]+"out","w"))
