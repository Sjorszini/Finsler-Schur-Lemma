"""Exact w-adic calculation for lambda=6/(1+u)^2. No truncation in s."""
import sympy as S
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
s=S.Symbol('s')
K=QQ.frac_field(s)
R,w=ring('w',K)
def lift(v): return R.ground_new(K.from_sympy(v))
x=lift(s)
def tr(p): return R.from_dict({k:v for k,v in p.items() if k[0]<=2})
def ds(p): return R.from_dict({k:K.from_sympy(K.to_sympy(v).diff(s)) for k,v in p.items()})
def U(p): return w*(ds(p)-p.diff(w))
def inv(p):
    c=R.ground_new(1/p[(0,)])
    h=1-c*tr(p)
    return tr(c*(1+h+h*h))
def residual(f):
    l=ds(f)-f.diff(w)
    T=tr(f+(w-x)*l+2*x*U(l))
    delta=tr(f*T-w*x*l*l)
    B=tr((f*(ds(f)/2-f.diff(w)+x*ds(l))-x*l*ds(f)/2)*inv(delta))
    a=tr((ds(f)/2-w*l*B)*inv(f))
    J=tr(4*a-2*B+2*U(B))
    ric=tr(2*a+4*x*ds(a)+4*(B+w*B.diff(w))-J-2*x*ds(J)
           +2*x*a*J+2*B*(w*J+2*x*U(J))-4*x*a*a
           -4*B*(w*(a-B)+2*x*U(a))-x*((a-B+2*U(B))**2+(a-B)**2))
    return tr(6*f*inv((1+x+w)**2)-ric)
M=1/(1+s)
p=1-w*lift(M)+w**2*lift(M**2+M**3/8)
F=residual(p)
assert all(i==2 for i, in F)
F3=S.factor(K.to_sympy(F[(2,)]))
r=S.symbols('r')
integrand=S.factor((s*F3/(6*M**3)).subs(s,r*r))
print('F3 =',F3)
print('integrand =',S.apart(integrand,r))
print('residue at i =',S.residue(integrand,r,S.I))
assert S.residue(integrand,r,S.I)!=0
