"""Exact checks for ricci-schur-majorant.tex. Run with Python 3 and SymPy."""
import sympy as S
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

R,w,s=ring('w,s',QQ)
M=18
def part(b,lo=0,hi=M):
    return R.from_dict({k:v for k,v in b.items() if lo<=2*k[0]+k[1]<=hi})
def inv(b):
    h=1-part(b)
    assert not h.get((0,0),0)
    out=term=R.one
    while term:
        term=part(term*h)
        out+=term
    return out
def E(b): return w*b.diff(w)
def D(b): return s*b.diff(s)
def P(b): return w*b.diff(s)
def U(b): return P(b)-E(b)
def V(b): return s*U(b)
def ric(h):
    f=1+w*h
    l=U(h)-h
    T=f+(w-s)*l+2*V(l)
    B=part(part(f*(P(h)/2-h-E(h)+D(l))-s*l*P(h)/2)*inv(f*T-w*s*l*l))
    a=part((P(h)/2-w*l*B)*inv(f))
    J=4*a-2*B+2*U(B)
    return part(2*a+4*D(a)+4*(B+E(B))-J-2*D(J)
                +2*s*a*J+2*B*(w*J+2*V(J))-4*s*a*a
                -4*B*(w*(a-B)+2*V(a))-s*((a-B+2*U(B))**2+(a-B)**2))
h=R.zero
for m in range(M+1):
    b=part(ric(h)-(w+s)*(1+w*h),m,m)
    h+=R.from_dict({(i,j):v/(2*(1+i)**2*(1+j)*(3+2*j)) for (i,j),v in b.items()})
assert not part(ric(h)-(w+s)*(1+w*h))
f=1+w*h
print('Residual vanishes through weight',M)
print('Profile through ordinary degree 4:',R.from_dict({k:v for k,v in f.items() if sum(k)<=4}))

# Independent comparison with Mo-Zhou Prop. 5.2, using phi=F/|y|.
# There r is base radius and angular variable is z, with w=r^2-z^2, s=z^2.
# Q=B, P_MZ=z*p, p=a-B. Work with arbitrary symbolic jets instead of truncation.
w,s=S.symbols('w s')
F=S.Function('F')(w,s)
l=F.diff(s)-F.diff(w)
B=(F*(F.diff(s)/2-F.diff(w)+s*l.diff(s))-s*l*F.diff(s)/2)/(F*(F+(w-s)*l+2*s*w*(l.diff(s)-l.diff(w)))-w*s*l*l)
phi=S.sqrt(F)
d=lambda b:b.diff(s)-b.diff(w)
q=(phi.diff(s)-2*phi.diff(w)+2*s*d(phi).diff(s))/((phi+2*(w-s)*d(phi)+4*w*s*d(d(phi))))
assert S.simplify(B-q)==0
assert S.simplify((F.diff(s)/2-w*l*B)/F-B-(phi.diff(s)/phi-(1+2*w*d(phi)/phi)*B))==0
a,B=[S.Function(t)(w,s) for t in ('a','B')]
p=a-B
J=4*a-2*B+2*w*d(B)
r1=2*B-p-2*s*p.diff(s)+2*w*B*(p+2*s*d(p))+s*p*p+2*s*p*B
r3=4*B.diff(w)-2*d(B)-4*s*d(B).diff(s)+2*w*B*(2*d(B)+4*s*d(d(B)))+4*B**2-4*w*s*d(B)**2-4*s*B*d(B)
ric3=(2*a+4*s*a.diff(s)+4*(B+w*B.diff(w))-J-2*s*J.diff(s)
      +2*s*a*J+2*w*B*(J+2*s*d(J))-4*s*a*a
      -4*w*B*(a-B+2*s*d(a))-s*((a-B+2*w*d(B))**2+(a-B)**2))
assert S.expand(ric3-2*r1-w*r3)==0
print('Mo-Zhou spray and Ricci identities agree for arbitrary jets')
