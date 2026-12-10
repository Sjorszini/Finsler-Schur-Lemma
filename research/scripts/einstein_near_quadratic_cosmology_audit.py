import sympy as s
import numpy as np
from scipy.integrate import solve_ivp
q,k=s.symbols('q k');p=s.Function('p')(q);d=s.diff(p,q);D=p*d+2*q*p*s.diff(d,q)-q*d*d;U=1-p*(d+2*q*s.diff(d,q))/(2*D);J=p*d/(2*D);Hp=J+2*q*s.diff(J,q)
R=3*(U**2+4*q*J*s.diff(U,q))+2*q*J*(6*s.diff(J,q)+4*q*s.diff(J,q,2))-Hp**2+4*J*Hp-6*J**2
S=-3*U-Hp-2*J
E=R+k*(S-3*p)
ys=s.symbols('p0:5');sub={s.diff(p,q,i):ys[i] for i in range(5)};E=E.xreplace(sub)
coef=s.factor(s.diff(E,ys[4]));print('highest coefficient',coef)
assert s.simplify(coef+4*q**3*ys[0]**3*ys[1]**2/(ys[0]*ys[1]+2*q*ys[0]*ys[2]-q*ys[1]**2)**3)==0
print('quadratic residual',s.factor(E.subs(dict(zip(ys,[q-1,1,0,0,0])))))
fun=s.lambdify((q,k,*ys[:4]),-E.subs(ys[4],0)/coef,'numpy',cse=True)
q0=.4; lo=.1; hi=.7
for kval in [1.,.9999,.999,.99]:
 def rhs(x,y): return [y[1],y[2],y[3],float(fun(x,kval,*y))]
 vals=[]
 for endpoint in [lo,hi]:
  sol=solve_ivp(rhs,(q0,endpoint),[q0-1,1,0,0],rtol=1e-10,atol=1e-12,dense_output=True,max_step=.01)
  assert sol.success, sol.message
  xx=np.linspace(q0,endpoint,601); y=sol.sol(xx); p0,p1,p2,p3=y
  Dv=p0*p1+2*xx*p0*p2-xx*p1**2
  a=p0-xx*p1+2*xx**2*p2+1; b=-2*xx**1.5*p2; c=p1+2*xx*p2-1; tang=p1-1
  norm=np.maximum(np.maximum(np.abs((a+c)/2+np.sqrt(((a-c)/2)**2+b*b)),np.abs((a+c)/2-np.sqrt(((a-c)/2)**2+b*b))),np.abs(tang))
  vals.append([np.max(np.abs(p0-(xx-1))),np.max(np.abs(p1-1)),np.max(np.abs(p2)),np.max(norm),np.max(Dv),np.min(p1)])
 print(kval,np.max(np.array(vals)[:,:5],axis=0),min(x[5] for x in vals))
b=s.symbols('b');series=s.series(E.subs(dict(zip(ys,[-1+q+b*q*q,1+2*b*q,2*b,0,0]))),q,0,2).removeO().expand()
assert s.simplify(series.coeff(q,1)-2*(k-1)*(5*b-1))==0
print('fixed-shape axis coefficient',s.factor(series.coeff(q,1)))
t=s.symbols('T');C=s.Function('C')(t);f=s.Function('f')(t);B=f*C**2
P=-1+C*q+B*q**2;dP=s.diff(P,q);eP=s.diff(dP,q);DP=P*dP+2*q*P*eP-q*dP**2
u=((dP+2*q*eP)*(s.diff(P,t)-2*q*s.diff(dP,t))+4*q*q*eP*s.diff(dP,t))/(4*DP)
v=(2*q*eP*(s.diff(P,t)-2*q*s.diff(dP,t))+2*(P-q*dP+2*q*q*eP)*s.diff(dP,t))/(4*DP)
tr=lambda expr:s.series(expr,q,0,2).removeO().expand()
u=tr(u);v=tr(v);div=2*u-2*q*s.diff(u,q)+3*v+2*q*s.diff(v,q)
ric=s.expand(2*s.diff(u,t)-s.diff(div,t)+2*u*div+4*q*(v-u)*s.diff(div,q)-(2*u-2*q*s.diff(u,q))**2-4*q*s.diff(u,q)*(v-2*q*s.diff(v,q))-(v+2*q*s.diff(v,q))**2-2*v**2)
H=s.diff(C,t)/(2*C);lam=3*(s.diff(H,t)+H**2)
assert s.simplify(ric.coeff(q,0)+lam)==0
assert s.simplify((ric.coeff(q,1)-lam*C)/C-(-5*s.diff(f,t,2)+10*H*s.diff(f,t)+(10*f-2)*s.diff(H,t)))==0
print('time-dependent axis identities verified')
