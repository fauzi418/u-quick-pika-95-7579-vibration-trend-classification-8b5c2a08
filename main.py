import json,math,os
from statistics import median as M
I=os.getenv('MAKEFUN_INPUT_DIR','/input');O=os.getenv('MAKEFUN_OUTPUT_DIR','/output')
f=os.listdir(I)[0]
d=json.load(open(I+'/'+f));t=d['timestamps'];y=[math.log10(v)for v in d['values']];N=len(y)
S=[M(y[max(0,k-1):k+2])for k in range(N)]
R=[M(y[k-1:k+2])if 0<k<N-1 and abs(y[k]-y[k-1])>.5 and abs(y[k]-y[k+1])>.5 else v for k,v in enumerate(y)]
s=sorted(S);g=gi=0
for i in range(N-1):
 if(q:=s[i+1]-s[i])>g:g,gi=q,i
K=[1]*N
if g>.15:
 F=s[gi]
 if(m:=max(a for a,b in zip(t,S)if b<=F))>min(a for a,b in zip(t,S)if b>F)or m>t[-1]-14:K=[b>F for b in S]
T,Y,W=([a for a,b in zip(x,K)if b]for x in(t,S,R));n=len(T)
def E(l,o):
 json.dump({'label':l,'onset_time':o},open(O+'/'+f[:-3]+'.out','w'));exit()
if n<15 or T[-1]-T[0]<14:E('insufficient_data',None)
A=[0.];B=[0.];C=[0.];D=[0.];F=[0.]
for a,b in zip(T,Y):
 for X,v in((A,a),(B,a*a),(C,b),(D,a*b),(F,b*b)):X+=[X[-1]+v]
def G(a,b):
 u,v,w,x,z=(X[b]-X[a]for X in(A,B,C,D,F));m=b-a;e=m*v-u*u
 if e<=0:return z-w*w/m
 h=(m*x-u*w)/e;i=(w-h*u)/m
 return z-i*w-h*x
k=10;d=0
for j in range(10,n-10):
 if(q:=abs((C[n]-C[j])/(n-j)-C[j]/j))>d:d,k=q,j
b=M(Y[:k]);p=max(Y)
J=[M(Y[j:j+5])-M(Y[max(0,j-10):j])if 2<j<n-2 else 0 for j in range(n)]
if d<.04 and p-b<.12 and max(J)<.04:E('no_change',None)
j=10;e=1e99
for q in range(10,n-10):
 if(r:=G(0,q)+G(q,n))<e:e,j=r,q
r=j if J[j]>=.03 else k;u=T[r]
B0=M(V)if(V:=[v for a,v in zip(T,Y)if u-25<=a<=u-10])else b
s0=0
while s0<n and T[s0]<u-25:s0+=1
def X(s,t):
 return next((j for j in range(s,n-5)if M(Y[j:j+3])>t and M(Y[j+3:j+6])>t),None)
o=X(s0,B0+.03)
if o is None:o=r
b=M(Y[:o])if o>=6 else b
def Q(o):
 return 2<=n-o<=5 and T[-1]-(T[o-1]if o else 2*T[o])/2<7
if Q(o):E('insufficient_data',None)
def Z(o,b):
 P=Y[o:];h=max(1,len(P)//3);m=M(P[h:2*h]or P);l=M(W[-7:]);k=sorted(W[o:])[-2]
 if k-l>=.5*(k-b)and k-b>=.15:return'spike_recovery'
 if l-b>=.06:return'sustained_rise'if l-m>=.06 else'step_stable'
 return'no_change'
l=Z(o,b)
if l=='step_stable'and(a:=X(s0,b+.5*(M(Y[-7:])-b)))is not None and not Q(a):
 c=M(Y[:a])if a>=6 else b
 if Z(a,c)=='step_stable':o,b=a,c
if l=='no_change'and p-b>=.15:
 j=max(range(n),key=Y.__getitem__)
 a=j
 while a>0 and Y[a-1]>b+.06:a-=1
 if a!=o and not Q(a):
  c=M(Y[:a])if a>=6 else b
  z=Z(a,c)
  if z!='no_change':o,b,l=a,c,z
E(l,T[o]if l!='no_change'else None)
