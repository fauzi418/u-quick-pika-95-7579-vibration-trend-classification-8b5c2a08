import json,os
from math import log10
from statistics import*
M=median
E=os.environ
p=E.get('MAKEFUN_INPUT_DIR','/input')
q=E.get('MAKEFUN_OUTPUT_DIR','/output')
f=[x for x in os.listdir(p)if x.endswith('.in')][0]
d=json.load(open(p+'/'+f))
t=d['timestamps'];y=[log10(v)for v in d['values']]
v=[M(y[max(0,k-1):k+2])for k in range(len(y))]
s=sorted(v)
g,c=max((s[i+1]-s[i],s[i])for i in range(len(s)-1))if len(s)>1 else(0,0)
k=[a>c for a in v]if g>.15 else[1]*len(y)
ta=[a for a,b in zip(t,k)if b];ys=[a for a,b in zip(v,k)if b];yr=[a for a,b in zip(y,k)if b]
n=len(ta)
L='insufficient_data';O=None
if n>=15 and ta[-1]-ta[0]>=14:
 B=[M(ys[j:j+5])for j in range(0,n,5)];T=[ta[j]for j in range(0,n,5)];m=len(B);b=M(B[:3])
 D=None
 for j in range(2,m-1):
  if B[j]>b+.06 and B[j+1]>b+.06:D=j;break
 def C(o):
  P=ta[o-1]if o else ta[o]
  return 2<=n-o<=5 and ta[-1]-(P+ta[o])/2<7
 def H(o,w):
  a=ys[o:];h=max(1,len(a)//3);d=M(a[h:2*h]or a);l=M(yr[-7:]);r=yr[o:];z=sorted(r);u=max(z[-2]if len(z)>1 else z[-1],max(a))
  if u-l>=.5*(u-w) and u-w>=.15:return'spike_recovery'
  if l-w>=.06:return'sustained_rise' if l-d>=.06 else'step_stable'
  return'no_change'
 def X(a,h):
  for j in range(a,n-5):
   if M(ys[j:j+3])>h and M(ys[j+3:j+6])>h:return j
 if D is None:
  L='no_change'
  if max(ys)-b>=.15:
   j=max(range(n),key=lambda i:ys[i]);a=j
   while a>0 and ys[a-1]>b+.06:a-=1
   if a:
    if C(a):L='insufficient_data'
    else:
     w=M(ys[:a])if a>=6 else b
     if H(a,w)=='spike_recovery':L='spike_recovery';O=ta[a]
 else:
  S=lambda n,T,Q,Y,W,V:V-Y*Y/n-(W-T*Y/n)**2/(Q-T*T/n)
  A=sum(T);Q=sum(x*x for x in T);Y=sum(B);W=sum(a*c for a,c in zip(T,B));V=sum(c*c for c in B)
  a=c=d=e=z=0;h=0;r=0;Z=1e99
  for j in range(m):
   if 3<=j<m-2:
    s=S(h,a,c,d,e,z)+S(m-h,A-a,Q-c,Y-d,W-e,V-z)
    if s<Z:Z=s;r=j
   x=T[j];g=B[j];a+=x;c+=x*x;d+=g;e+=x*g;z+=g*g;h+=1
  R=T[r]
  w=[u for u2,u in zip(ta,ys) if R-25<=u2<=R-10]
  l=M(w)if w else b
  j0=0
  while j0<n and ta[j0]<R-25:j0+=1
  o=X(j0,l+.03)
  if o is None:o=r*5
  w2=M(ys[:o])if o>=6 else b
  if C(o):L='insufficient_data'
  else:
   L=H(o,w2)
   if L=='step_stable':
    l2=M(ys[-7:]);h2=w2+.5*(l2-w2);a2=X(j0,h2)
    if a2 is not None and not C(a2):
     w3=M(ys[:a2])if a2>=6 else b
     if H(a2,w3)=='step_stable':o=a2;w2=w3
   O=ta[o] if L!='no_change' else None
json.dump({'label':L,'onset_time':O},open(q+'/'+f[:-3]+'.out','w'))
