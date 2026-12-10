import sympy as s
q,t=s.symbols('q t',positive=True)
H=s.Function('h')(t); w=s.Function('w')(t,q); C=s.Function('C')(t)
dq=lambda x,n=1:s.diff(x,q,n)
dt=lambda x,n=1:s.diff(x,t,n)
p0=q-1
D1=w+(q-1)*dq(w)+2*q*(q-1)*dq(w,2)-2*q*dq(w)
B0=-2*H*(q+1); B1=dt(w)+2*H*w-2*q*(dt(dq(w))+2*H*dq(w)); A1=dq(w)+2*q*dq(w,2)
U0=H*(q+1)/2; V0=H
U1=s.expand(-(B1+A1*B0+8*q*q*H*dq(w,2))/4 + U0*D1)
V1=s.expand(-(2*q*dq(w,2)*B0-2*(dt(dq(w))+2*H*dq(w))+4*H*(w-q*dq(w)+2*q*q*dq(w,2)))/4+V0*D1)
x=s.symbols('eps'); p=p0+x*w; d=dq(p); e=dq(d); D=p*d+2*q*p*e-q*d*d
numU=(d+2*q*e)*(dt(p)+2*H*p-2*q*(dt(d)+2*H*d))+4*q*q*e*(dt(d)+2*H*d)
numV=2*q*e*(dt(p)+2*H*p-2*q*(dt(d)+2*H*d))+2*(p-q*d+2*q*q*e)*(dt(d)+2*H*d)
assert s.expand(s.diff(numU/(4*D),x).subs(x,0)-U1)==0
assert s.expand(s.diff(numV/(4*D),x).subs(x,0)-V1)==0
T=lambda U,V:2*U-2*q*dq(U)+3*V+2*q*dq(V)
N=lambda U,V:s.Matrix([[2*U-2*q*dq(U),2*s.sqrt(q)*dq(U)],[s.sqrt(q)*(V-2*q*dq(V)),V+2*q*dq(V)]])
T0,T1=T(U0,V0),T(U1,V1); N0,N1=N(U0,V0),N(U1,V1)
R0=s.expand(2*dt(U0)-dt(T0)+2*U0*T0+4*q*(V0-U0)*dq(T0)-s.trace(N0*N0)-2*V0**2)
R1=s.expand(2*dt(U1)-dt(T1)+2*U1*T0+2*U0*T1+4*q*((V1-U1)*dq(T0)+(V0-U0)*dq(T1))-2*s.trace(N0*N1)-4*V0*V1)
g0=s.diag(-1,1)
g1=s.Matrix([[w-q*dq(w)+2*q*q*dq(w,2),-2*q**s.Rational(3,2)*dq(w,2)],[-2*q**s.Rational(3,2)*dq(w,2),dq(w)+2*q*dq(w,2)]])
ginv1=-g0*g1*g0
hess=lambda f:s.Matrix([[2*f-2*q*dq(f)+4*q*q*dq(f,2),-4*q**s.Rational(3,2)*dq(f,2)],[-4*q**s.Rational(3,2)*dq(f,2),2*dq(f)+4*q*dq(f,2)]])
Hric0=s.expand(s.trace(g0*hess(R0))+4*dq(R0))
Hric1=s.expand(s.trace(g0*hess(R1)+ginv1*hess(R0))+4*dq(R1)-4*dq(w)*dq(R0))
tau=s.expand(dq(w,2)-dq(D1)/2)
m=s.expand(dt(tau)+4*q*(U0-V0)*dq(tau)+(4*U0-3*V0+2*q*dq(U0-V0))*tau)
n=s.expand(dt(m)+4*q*(U0-V0)*dq(m)+(2*U0-3*V0+2*q*dq(U0-V0))*m)
cov=lambda f:s.Matrix([-2*q*f,2*s.sqrt(q)*f])
def jac(f,deg):
 c=cov(f);return s.Matrix.hstack(deg*c-2*q*c.diff(q),2*s.sqrt(q)*c.diff(q))
P=cov(m); HP=hess(U0)*P[0]+hess(s.sqrt(q)*V0)*P[1]; Htan=2*dq(U0)*P[0]+2*s.sqrt(q)*dq(V0)*P[1]
Pc1=s.expand(s.trace(g0*(jac(n,1)+cov(dt(m))*s.Matrix([[1,0]])-jac(m,0)*N0-HP))+2*(2*n-2*m*V0-Htan))
E0=s.expand(6*R0-p0*(Hric0-2*C)); E1=s.expand(6*R1-w*(Hric0-2*C)-p0*(Hric1+2*Pc1))
print('R0',R0,'E0',s.factor(E0)); print('U1',s.factor(U1),'V1',s.factor(V1)); print('tau',s.factor(tau))
ops={}
for i in range(3):
 for j in range(7):
  jet=s.diff(w,t,i,q,j); coeff=s.factor(E1.coeff(jet))
  if coeff!=0:ops[i,j]=coeff; print((i,j),coeff)
assert s.expand(E1-s.Add(*(c*s.diff(w,t,i,q,j) for (i,j),c in ops.items())))==0
k,xi,eta=s.symbols('k xi eta'); symbol=sum(c*xi**i*eta**j for (i,j),c in ops.items() if i+j==6)
assert s.expand(symbol+4*q*q*(q-1)**3*eta**4*(xi+2*q*(q-1)*H*eta)**2)==0
for j in range(2,7):
 ex=s.expand(E1.subs(w,q**j).doit().subs({s.diff(H,t):k*H**2,C:(6-3*k)*H**2})); got=s.factor(ex.coeff(q,j-2)/H**2)
 assert s.expand(got-2*j*(j-1)*(2*j-1)*(2*j+1)*(2*j*j-(k+3)*j+2*k))==0
print('principal symbol and stationary indicial checks passed')
# separated null test
d,e=s.symbols('d e',nonzero=True); U=V=s.Integer(1); Uq=(d+2*q*e)/(2*q*d); Vq=e/d; Tn=2*U-2*q*Uq+3*V+2*q*Vq
Nn=s.Matrix([[2*U-2*q*Uq,2*s.sqrt(q)*Uq],[s.sqrt(q)*(V-2*q*Vq),V+2*q*Vq]])
assert s.simplify(k*(2*U-Tn)+2*U*Tn-s.trace(Nn*Nn)-2*V**2-2+2*k)==0
from scipy.optimize import brentq
import math
target=4*math.log(1.5)-2*math.log(2)
f=lambda delta:-2*math.log(1-delta)+(2*math.log(2)-math.log(1-delta))*delta/(1-delta)-target
print('null rigidity norm lower bound',brentq(f,0,.2))
