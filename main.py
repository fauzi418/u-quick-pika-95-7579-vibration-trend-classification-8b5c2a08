import json,math as m,os
d=lambda a:sorted(a)[len(a)//2]
def s(t,v):
 l=[m.log10(x)for x in v]
 a=sorted(l)
 g,j=max((D-c,k)for k,(c,D)in enumerate(zip(a,a[1:])))
 h=a[j]if g>.15 else-1e9
 A=[(x,y)for x,y in zip(t,l)if y>h]
 n=len(A)
 if n<15 or A[-1][0]-A[0][0]<14:return'insufficient_data',None
 T=[x for x,_ in A];X=[y for _,y in A]
 B=[(A[k][0],d([y for _,y in A[k:k+5]]))for k in range(0,n,5)]
 Y=[y for _,y in B]
 b=d(Y[:3]);e=d(Y[-3:]);p=max(Y);q=Y.index(p)
 Z=[-9]+X+[-9]
 E=[A[k][0]for k in range(n)if X[k]>b+.06 and(Z[k]>b+.06 or Z[k+2]>b+.06)]
 if 2<=len(E)<=5 and A[-1][0]-E[0]<7:return'insufficient_data',None
 M=[d(X[max(0,i-1):i+2])for i in range(n)]
 N=list(zip(T,M))
 def C(L,U,a=0,I=1):
  for k in range(a,len(L)-1):
   if L[k][1]>=U and L[k+1][1]>=U:
    if k and L[k-1][1]<U and L[k][1]>L[k-1][1] and I:
     f=(U-L[k-1][1])/(L[k][1]-L[k-1][1]);return L[k-1][0]+f*(L[k][0]-L[k-1][0])
    return L[k][0]
 if e-b>.05 or p-b>.2:
  r=C(B,b+.25*(e-b),0,0)or B[0][0]
  F=lambda x:next((k for k in range(n)if T[k]>=x),0)
  z=F(r-10);w=F(r-25)
  if q<len(B)-2 and p-e>.15:L='spike_recovery';U=b+.5*(p-b);a=z
  else:
   P=[(x,y)for x,y in B if x>=r]
   R=0
   if len(P)>=2:
    sl=(P[-1][1]-P[0][1])/(P[-1][0]-P[0][0])if P[-1][0]>P[0][0] else 0
    R=sl>.007
   if R:
    lb=[y for x,y in B if r-25<=x<=r-10]
    L='sustained_rise';U=(d(lb)if lb else b)+.03;a=w
   else:L='step_stable';U=b+.5*(e-b);a=z
  o=C(N,U,a)
  return L,o if o is not None else r
 p3=max(M);i3=M.index(p3)
 if p3-b>.15 and p3-e>.1 and i3<n-5:
  o=C(N,b+.5*(p3-b))
  return'spike_recovery',o if o is not None else A[i3][0]
 return'no_change',None
G=os.environ.get;i=G('MAKEFUN_INPUT_DIR','/input');O=G('MAKEFUN_OUTPUT_DIR','/output')
f=[x for x in os.listdir(i)if'.in'in x][0]
y=json.load(open(i+'/'+f));L,a=s(y['timestamps'],y['values'])
json.dump({'label':L,'onset_time':a},open(O+'/'+f[:-3]+'.out','w'))
