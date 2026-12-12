"""Exact checks for the coefficientwise one-variable majorant and integral iteration.
Run with optional maximum total degree (default 10)."""
import sys
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ
N=int(sys.argv[1]) if len(sys.argv)>1 else 10
R,v,s=ring('v,s',QQ)
eps=QQ(1,16); w=eps*v; q=v+s

def cut(b):
    return R.from_dict({ij:c for ij,c in R(b).items() if sum(ij)<=N})
def E(b): return v*b.diff(v)
def D(b): return s*b.diff(s)
def P(b): return w*b.diff(s)
def A(b): return E(b)-P(b)
def C(b): return cut(s*A(b))
def I1(b): return R.from_dict({(i,j):c/(j+1) for (i,j),c in b.items()})
def I3(b): return R.from_dict({(i,j):c/(2*j+3) for (i,j),c in b.items()})
def Ie(b): return R.from_dict({(i,j):c/(i+1) for (i,j),c in b.items()})
def J(b):
    term=Ie(b); out=term
    while term:
        term=Ie(P(term)); out+=term
    assert out+A(out)==b
    return out

def le(b,c):
    return all(abs(a)<=c.get(ij,0) for ij,a in b.items())

def step(U,V,a):
    h,Z=I1(U),I3(V)
    H=J(h); B=J(Z+a); phi=1+w*H
    aa=cut(P(H)+2*w*B*h-w*H*a)
    VV=cut((w+s)*phi**2/2-2*aa-2*P(B)-2*w*B*(B-Z)
           +s*(Z**2+2*a*Z+(B-Z-a)**2)-4*B*C(Z))
    UU=cut(-(J(I3(VV)+aa)+P(H)+B*(w*H+2*(s-w)*h+4*C(h)))/2)
    return UU,VV,aa

# Construct scalar majorant by coefficient recursion; use the two-variable
# ring only for substituting q=v+s. All coefficients are nonnegative.
Y=R.zero
for _ in range(N):
    Y=cut(q*(1+q*Y)**2+120*q*Y**2)
assert Y==cut(q*(1+q*Y)**2+120*q*Y**2)
assert all(c>=0 for c in Y.values())
# Test the operator bounds on the saturating input and on a signed profile.
for b in (Y, R.from_dict({(i,j):(-1)**(i+j+i)*c for (i,j),c in Y.items()})):
    assert le(J(b),Y)
    assert le(P(J(b)),Y*eps/(1-eps))
    for I in (I1,I3):
        assert le(I(b),Y)
        assert le(C(I(b)),cut((1+eps)*q*Y))

U=V=a=R.zero
for n in range(1,2*N+1):
    U,V,a=step(U,V,a)
    assert all(le(b,Y) for b in (U,V,a))
assert step(U,V,a)==(U,V,a)
h,Z=I1(U),I3(V); H=J(h); B=J(Z+a); phi=1+w*H
assert cut(phi*a-P(H)-2*w*B*h)==0
assert cut(B*(phi+2*(s-w)*h+4*C(h))+P(H)+2*(h+D(h)))==0
Q=B+A(B)
ric=cut(6*Q-2*a+4*P(B)+4*w*B*(a+B-Q)
        +2*s*(a*a-Q*Q-(B-Q)**2)+4*D(Q-a)+8*B*C(Q-a))
assert cut(ric-(w+s)*phi**2)==0
f=cut(phi**2)
known={(1,1):QQ(-1,20),(2,0):QQ(-29,480),(1,3):QQ(7,7200),
       (2,2):QQ(1721,403200),(3,1):QQ(2003,403200),(4,0):QQ(44633,38707200)}
for (i,j),c in known.items():
    if i+j<=N: assert f.get((i,j),0)==eps**i*c
# Check the analytic root identity, independent of the recurrence.
z=sp.symbols('z'); root=2*z/(1-2*z*z+sp.sqrt(1-484*z*z))
assert sp.simplify(root-z*(1+z*root)**2-120*z*root**2)==0
print(f'All exact checks passed through total degree {N}, after {2*N} iterations.')
