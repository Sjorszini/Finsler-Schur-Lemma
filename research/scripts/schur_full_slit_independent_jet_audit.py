"""Independent sparse multivariate rational Taylor-jet Ricci check."""
from fractions import Fraction as F
import sympy as S
from functools import lru_cache
from math import factorial
n=3; N=2*n; degree=4; zero=(0,)*N
class J:
 def __init__(self,x=0): self.v=x if isinstance(x,dict) else ({zero:F(x)} if x else {})
 def __add__(self,o):
  o=o if isinstance(o,J) else J(o);d=self.v.copy()
  for k,v in o.v.items():d[k]=d.get(k,0)+v
  return J({k:v for k,v in d.items() if v})
 __radd__=__add__
 def __neg__(self):return J({k:-v for k,v in self.v.items()})
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):
  if not isinstance(o,J):return J({k:v*o for k,v in self.v.items() if v*o})
  d={}
  for k,v in self.v.items():
   for l,w in o.v.items():
    p=tuple(a+b for a,b in zip(k,l))
    if sum(p)<=degree:d[p]=d.get(p,0)+v*w
  return J({k:v for k,v in d.items() if v})
 __rmul__=__mul__
 def inv(self):
  a=self.v[zero];z=1-self*(1/a);r=J(1);t=J(1)
  for i in range(degree):t=t*z;r=r+t
  return r*(1/a)
 def __truediv__(self,o):return self*o.inv() if isinstance(o,J) else self*F(1,o)
 def der(self,ids):
  k=tuple(ids.count(i) for i in range(N));v=self.v.get(k,0)
  for a in k:v*=factorial(a)
  return S.Rational(v)
def var(v,i):
 k=list(zero);k[i]=1;return J({zero:v,tuple(k):F(1)})
w,s=S.symbols('w s'); f=1+w/5+s/7+2*w*s/13-w*w/11+s*s/19
fw=S.diff(f,w);fs=S.diff(f,s);ell=fs-fw
T=f+(w-s)*ell+2*w*s*(S.diff(ell,s)-S.diff(ell,w));D=f*T-w*s*ell**2
B=(f*(2*fs-4*fw+4*s*(S.diff(fs,s)-S.diff(fs,w)))-2*s*ell*fs)/(4*D);a=fs/(2*f)-w*ell*B/f
Jb=(n+1)*a-(n-1)*B+2*w*(S.diff(B,s)-S.diff(B,w))
R=2*(a+2*s*S.diff(a,s)+2*w*S.diff(B,w)+(n-1)*B)-Jb-2*s*S.diff(Jb,s)+2*(s*a*Jb+w*B*(Jb+2*s*(S.diff(Jb,s)-S.diff(Jb,w))))-4*s*a*a-4*w*B*(a+2*s*(S.diff(a,s)-S.diff(a,w))-B)-s*(a-B+2*w*(S.diff(B,s)-S.diff(B,w)))**2-(n-2)*s*(a-B)**2
for x0,y0 in [([F(1,5),F(1,7),F(-1,4)],[F(2),F(-1),F(1)]),([F(1,4),F(-1,3),F(1,6)],[F(0),F(1),F(0)])]:
 x=[var(v,i) for i,v in enumerate(x0)];y=[var(v,i+n) for i,v in enumerate(y0)];Y=sum(v*v for v in y);xy=sum(a*b for a,b in zip(x,y));sv=xy*xy/Y;wv=sum(v*v for v in x)-sv
 L=Y*(1+wv/5+sv/7+2*wv*sv/13-wv*wv/11+sv*sv/19)
 def g(ids):return S.Matrix(n,n,lambda i,j:L.der([n+i,n+j,*ids])/2)
 def rhs(ids):
  def entry(i):
   v=sum(y0[a]*L.der([a,n+i,*ids]) for a in range(n))-L.der([i,*ids])
   for k,idx in enumerate(ids):
    if idx>=n:v+=L.der([idx-n,n+i,*ids[:k],*ids[k+1:]])
   return v/4
  return S.Matrix([entry(i) for i in range(n)])
 g0=g([]);inv=g0.inv();G=inv*rhs([]);dG=[inv*(rhs([i])-g([i])*G) for i in range(N)]
 @lru_cache(None)
 def ddG(i,j):return inv*(rhs([i,j])-g([i,j])*G-g([i])*dG[j]-g([j])*dG[i])
 Ny=S.Matrix.hstack(*dG[n:]); ric=2*sum(dG[i][i] for i in range(n))-sum(y0[j]*ddG(j,n+i)[i] for i in range(n) for j in range(n))+2*sum(G[j]*ddG(n+j,n+i)[i] for i in range(n) for j in range(n))-S.trace(Ny*Ny)
 ss=S.Rational(sv.v[zero]);ww=S.Rational(wv.v[zero]);ys=S.Rational(Y.v[zero]);xx=S.Rational(xy.v[zero]); ar=a.subs({w:ww,s:ss});br=B.subs({w:ww,s:ss});gr=S.Matrix([ar*xx*y0[i]+br*(ys*x0[i]-xx*y0[i]) for i in range(n)])
 assert G==gr
 assert ric==ys*R.subs({w:ww,s:ss})
 print('independent exact coordinate Ricci check passed:',float(ric))
