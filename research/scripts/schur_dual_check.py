"""Dimension-three radial momentum formula and rational co-sphere tests."""
import sympy as S
t,p=S.symbols('t p')
E=S.Function('E')(t,p)
z=-E.diff(p)
U=z.diff(p)
V=z/p
f=E+p*z
dz=lambda a:a.diff(p)/U
dt=lambda a:a.diff(t)-z.diff(t)*dz(a)
A=f.diff(t)/(2*f)
B=A-z.diff(t)/(2*z)
J=2*A-z*dz(A)+2*B+z*dz(B)
R=2*dt(A)-dt(J)+2*A*J+2*z*(B-A)*dz(J)-(2*A-z*dz(A))**2-2*dz(A)*z*(B-z*dz(B))-(B+z*dz(B))**2-B**2
def logd(b): return b.diff(t)/b
def length(b):
    h=(logd(f)-logd(b))/2
    return -h.diff(t)-h*h+h*logd(f)
diff=R-length(U)-length(V)
jets=sorted(diff.atoms(S.Derivative),key=str)
assert S.cancel(diff.xreplace(dict(zip([E]+jets,S.symbols('j:'+str(len(jets)+1))))))==0
print('Flat angular block agrees for arbitrary radial momentum jets')
q,a,b,c,P=S.symbols('q a b c P')
H=a+b*q+c/(q-P)
assert S.cancel((H-q*H.diff(q))*(q-P)**2-a*(q-P)**2-c*(2*q-P))==0
d,m=S.symbols('d m',positive=True)
x=S.symbols('x')
logH=-d/x+a
ratio=S.cancel((P+x)*(logH/(1-(P+x)*logH))**2)
assert S.simplify(ratio.diff(x).subs(x,0)+(1+2/d)/P**2)==0
def coeff(k): return (m-k)/2+(m*m-k*k)/4
assert S.simplify(coeff(0)+coeff(m-1)-(m*m+4*m+1)/4)==0
print('Pole expansion and moving zero coefficients agree')
