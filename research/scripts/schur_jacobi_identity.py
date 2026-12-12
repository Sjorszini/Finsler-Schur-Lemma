"""Jacobi computation for the full spherical ansatz. Exact SymPy identities."""
import sympy as sp
w,s=sp.symbols('w s')
u=w+s
def U(h): return w*(h.diff(s)-h.diff(w))
def T(h): return h.diff(s)-2*B*U(h)
phi=sp.Function('phi')(w,s)
ell=phi.diff(s)-phi.diff(w)
M=phi-2*s*ell
K=M-2*U(M)
B=-M.diff(s)/K
a=T(phi)/phi
q=w*M**2
assert sp.expand(q.diff(w)-q.diff(s)-M*K)==0
assert sp.cancel(T(q))==0
assert sp.cancel(T(M)+B*M)==0
assert sp.cancel(T(K)+(B-2*U(B))*K)==0
f=phi**2
l=f.diff(s)-f.diff(w)
delta=f*(f+(w-s)*l+2*s*U(l))-w*s*l*l
assert sp.expand(delta-phi**3*K)==0
assert sp.cancel(B-(f*(f.diff(s)/2-f.diff(w)+s*l.diff(s))-s*l*f.diff(s)/2)/delta)==0
assert sp.cancel(a-(f.diff(s)/2-w*l*B)/f)==0
print("Momentum, determinant and two logarithmic derivatives verified")
a,B=[sp.Function(k)(w,s) for k in ('a','B')]
b=a-B
c=b+2*U(B)
d=1-2*w*B
def curvature(g):
    return -2*s*T(g)-(d-2*s*a)*g-s*g*g
jac=w/u**2+curvature(d/s+c)+curvature(1/u+b)
J=4*a-2*B+2*U(B)
spray=(2*a+4*s*a.diff(s)+4*(B+w*B.diff(w))-J-2*s*J.diff(s)
       +2*s*a*J+2*B*(w*J+2*s*U(J))-4*s*a*a
       -4*B*(w*(a-B)+2*s*U(a))-s*((a-B+2*U(B))**2+(a-B)**2))
regular=2*B-2*T(d)+d*(2*a-3*c-b)+2*s*a*(c+b)-s*(c*c+b*b)-2*s*T(c+b)
assert sp.cancel(jac-regular)==0
assert sp.expand(regular-spray)==0
print("Both apparent poles cancel. Jacobi trace equals spray trace identically.")
