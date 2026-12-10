import numpy as np
from scipy.integrate import solve_ivp
from fractions import Fraction as F
from math import factorial
N=20; dtype=F
class J:
 def __init__(self,x=0):
  if isinstance(x,J): self.v=x.v.copy();return
  if np.isscalar(x):x=[x]
  self.v=np.zeros(N,dtype=object if dtype==F else float)
  if dtype==F:self.v[:]=F(0);self.v[:len(x)]=[F(v) for v in x]
  else:self.v[:len(x)]=x
 def __add__(self,o):return J(self.v+(o.v if isinstance(o,J) else J(o).v))
 __radd__=__add__
 def __neg__(self):return J(-self.v)
 def __sub__(self,o):return self+-o
 def __rsub__(self,o):return -self+o
 def __mul__(self,o):return J(np.convolve(self.v,o.v)[:N] if isinstance(o,J) else self.v*o)
 __rmul__=__mul__
 def inv(self):
  a=np.zeros(N,dtype=self.v.dtype);a[0]=1/self.v[0]
  for i in range(1,N):a[i]=-np.dot(self.v[1:i+1],a[i-1::-1])/self.v[0]
  return J(a)
 def __truediv__(self,o):return self*o.inv() if isinstance(o,J) else self*(1/o)
 def __rtruediv__(self,o):return self.inv()*o
 def __pow__(self,n):
  if n<0:return self.inv()**(-n)
  out=J(1)
  for _ in range(n):out=out*self
  return out
 def d(self,n=1):
  out=self
  for _ in range(n):out=J(np.arange(1,N)*out.v[1:])
  return out
def calc(coeff,k,C,center=0):
 q=J([center,1]);p=J(coeff);d=p.d();e=d.d();D=p*d+2*q*p*e-q*d*d
 w=-p*d/(2*D); V=1-p*q*e/D; U=V+w
 R=8*q*q*w*w.d(2)-4*q*q*w.d()**2-12*q*w*V.d()+(4*q*w+2*q)*w.d()+3*V*V+6*V*w-3*V+(k-1)*(2*q*w.d()-3*V)
 tau=e/d+D.d()/(2*D)
 m=4*q*w*tau.d()+(V+4*w+2*q*w.d())*tau
 H=2*(2*q*e+d)/D*R+2*(4*q*p*e-4*q*d*d+3*p*d)/(D*d)*R.d()+4*q*p/D*R.d(2)
 P0=2*(8*q*q*p*d*w.d(2)+16*q*q*p*e*w.d()-10*q*q*d*d*w.d()-8*q*V*p*e+5*q*V*d*d+8*q*p*w*e-6*q*p*V.d()*d+22*q*p*d*w.d()+4*q*p*e-6*q*w*d*d-3*q*d*d-6*V*p*d+6*p*w*d+3*p*d)/(D*d)
 P1=4*q*(8*q*p*w*e+8*q*p*d*w.d()-6*q*w*d*d-2*V*p*d+12*p*w*d+p*d)/(D*d)
 P2=16*q*q*p*w/D
 Pc=P0*m+P1*m.d()+P2*m.d(2)+(k-1)*2*(-3*d*d*m*q+3*d*m*p+2*d*m.d()*p*q+4*e*m*p*q)/(d*D)
 return (6*R-p*(H+2*Pc-2*C)).v
def series(k,C,n=13):
 global N,dtype
 N=n+7;dtype=F; cs=[F(-1),F(1)]
 for j in range(2,n+1):
  b=2*j*(j-1)*(2*j-1)*(2*j+1)*(2*j*j-(k+3)*j+2*k)
  cs.append(-calc(cs,k,C)[j-2]/b)
 assert all(x==0 for x in calc(cs,k,C)[:n-1]);return cs
def integrate(k,C,cs,q0=.08,end=.95,rtol=3e-10):
 global N,dtype
 N=7;dtype=float;k=float(k);C=float(C)
 def rhs(q,y):
  p,d,e=y[:3];D=p*d+2*q*p*e-q*d*d;lead=-16*q**4*p**5*d*d/D**4
  return [*y[1:],-calc([y[i]/factorial(i) for i in range(6)],k,C,q)[0]/lead]
 ini=[sum(float(cs[j])*factorial(j)/factorial(j-i)*q0**(j-i) for j in range(i,len(cs))) for i in range(6)]
 def stop(q,y):return -y[0]-.0005
 stop.terminal=True
 sol=solve_ivp(rhs,(q0,end),ini,method='DOP853',rtol=rtol,atol=rtol*.01,dense_output=True,max_step=.02,events=stop)
 def err(q,p,d,e):
  a=p-q*d+2*q*q*e+1; b=-2*q**1.5*e; c=d+2*q*e-1
  return np.maximum(np.maximum(np.abs((a+c)/2+np.hypot((a-c)/2,b)),np.abs((a+c)/2-np.hypot((a-c)/2,b))),np.abs(d-1))
 qmax=sol.t[-1]; print('k,C,success,qmax',k,C,sol.success,qmax,flush=True)
 for bound in [.114244,.25,.5,.75,.9,.95]:
  if bound<=qmax+1e-12:
   qs=np.linspace(q0,bound,500);p,d,e=sol.sol(qs)[:3]; D=p*d+2*qs*p*e-qs*d*d
   print('  q<=',bound,'maxg',max(err(qs,p,d,e)),'minDneg',min(-D),'minpprime',min(d),'clockdiff',np.sqrt(-p[-1]/(1-bound))-1,flush=True)
 return sol
if __name__=='__main__':
 for k in [F(1,2),F(9,10),F(99,100),F(999,1000),F(1)]:
  C=6-3*k;cs=series(k,C); print('first coefficients',cs[:7],flush=True)
  if k==F(1,2):assert cs[:5]==[F(-1),F(1),F(0),F(-1,595),F(-176,101745)]
  integrate(k,C,cs)
 for k in [F(1,2),F(99,100)]:
  C=6-3*k;integrate(k,C,series(k,C,15),q0=.1,rtol=3e-11)
