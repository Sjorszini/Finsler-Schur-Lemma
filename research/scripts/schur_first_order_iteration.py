"""Exact first-order integral iteration for normalized spherical norm."""
from sympy.polys.rings import ring
from sympy import QQ
import sympy as sp
import sys
R,w,s=ring('w,s',QQ)
N=int(sys.argv[1]) if len(sys.argv)>1 else 16

def cut(p,n=None):
    n=N if n is None else n
    return R.from_dict({(i,j):c for (i,j),c in R(p).items() if 2*i+j<=n})
def E(p): return w*p.diff(w)
def D(p): return s*p.diff(s)
def P(p): return cut(w*p.diff(s))
def A(p): return E(p)-P(p)
def C(p): return cut(s*A(p))
def I1(p): return R.from_dict({(i,j):c/(j+1) for (i,j),c in p.items()})
def I3(p): return R.from_dict({(i,j):c/(2*j+3) for (i,j),c in p.items()})
def J(p):
    # (1+E-P)^(-1), triangular and polynomial (finite sum).
    def Ie(p): return R.from_dict({(i,j):c/(i+1) for (i,j),c in p.items()})
    q=Ie(p); ans=q
    while q:
        q=Ie(P(q)); ans+=q
    assert cut(ans+A(ans)-p)==0
    return ans

def step(U,V,a):
    h,Z=I1(U),I3(V)
    H=J(h); B=J(Z+a); phi=1+w*H
    aa=cut(P(H)+2*w*B*h-w*H*a)
    VV=cut((w+s)*phi**2/2-2*aa-2*P(B)-2*w*B*(B-Z)
           +s*(Z**2+2*a*Z+(B-Z-a)**2)-4*B*C(Z))
    UU=cut(-(J(I3(VV)+aa)+P(H)+B*(w*H+2*(s-w)*h+4*C(h)))/2)
    return UU,VV,aa

def identities():
    w,s,a,B,aw,as_,Bw,Bs,Bww,Bws,Bss=sp.symbols('w s a B aw as Bw Bs Bww Bws Bss')
    Q=B+w*(Bw-Bs); Qw=2*Bw-Bs+w*(Bww-Bws); Qs=Bs+w*(Bws-Bss)
    Z=Q-a; Zw=Qw-aw; Zs=Qs-as_
    J=4*a-2*Q; Jw=4*aw-2*Qw; Js=4*as_-2*Qs
    old=2*(a+2*s*as_+2*w*Bw+2*B)-J-2*s*Js+2*s*a*J+2*w*B*(J+2*s*(Js-Jw))-4*s*a*a-4*w*B*(a+2*s*(as_-aw)-B)-s*(a-B+2*w*(Bs-Bw))**2-s*(a-B)**2
    new=6*Z+4*s*Zs+4*a+4*w*Bs+4*w*B*(B-Z)-2*s*(Z**2+2*a*Z+(B-Z-a)**2)+8*B*s*w*(Zw-Zs)
    assert sp.expand(old-new)==0
    print('Exact arbitrary-jet curvature identity passed.')

def run():
    U=V=a=R.zero
    for n in range(1,N+1):
        old=U,V,a
        U,V,a=step(*old)
        assert all(cut(p-q,n-1)==0 for p,q in zip((U,V,a),old))
        print(n,len(U),len(V),len(a),flush=True)
    assert step(U,V,a)==(U,V,a)
    h,Z=I1(U),I3(V); H=J(h); B=J(Z+a); phi=1+w*H; Q=B+A(B)
    assert cut(Q-a-Z)==0
    assert cut(phi*a-P(H)-2*w*B*h)==0
    assert cut(B*(phi+2*(s-w)*h+4*C(h))+P(H)+2*(h+D(h)))==0
    ric=cut(6*Q-2*a+4*P(B)+4*w*B*(a+B-Q)
            +2*s*(a*a-Q*Q-(B-Q)**2)+4*D(Q-a)+8*B*C(Q-a))
    assert cut(ric-(w+s)*phi**2)==0
    f=cut(phi**2)
    for key,c in { (1,1):QQ(-1,20),(2,0):QQ(-29,480),(1,3):QQ(7,7200),(2,2):QQ(1721,403200),
                 (3,1):QQ(2003,403200),(4,0):QQ(44633,38707200),
                 (1,5):QQ(-11,1123200),(2,4):QQ(-90287,691891200),
                 (3,3):QQ(-119478283,373621248000),(4,2):QQ(-858132239,5579410636800),
                 (5,1):QQ(183883703,1937295360000),(6,0):QQ(-10574048437,557941063680000)}.items():
        if 2*key[0]+key[1]<=N: assert f.get(key)==c,(key,f.get(key),c)
    print('Exact identities and coefficients passed.')
if __name__=='__main__':
    identities()
    run()
