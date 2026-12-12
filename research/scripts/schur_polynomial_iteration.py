"""Exact compact formula and polynomial iteration, truncated by weight."""
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ

# Independent checks of identities against the original spray/trace formulas.
def identities():
    w,s,a,B,aw,as_,Bw,Bs,Bww,Bws,Bss=sp.symbols('w s a B aw as Bw Bs Bww Bws Bss')
    Q=B+w*(Bw-Bs)
    Qw=2*Bw-Bs+w*(Bww-Bws)
    Qs=Bs+w*(Bws-Bss)
    J=4*a-2*Q
    Jw=4*aw-2*Qw
    Js=4*as_-2*Qs
    old=2*(a+2*s*as_+2*w*Bw+2*B)-J-2*s*Js+2*s*a*J+2*w*B*(J+2*s*(Js-Jw))-4*s*a*a-4*w*B*(a+2*s*(as_-aw)-B)-s*(a-B+2*w*(Bs-Bw))**2-s*(a-B)**2
    new=6*Q-2*a+4*w*Bs+4*w*B*(a+B-Q)+2*s*(a*a-Q*Q-(B-Q)**2)+4*s*(Qs-as_+2*B*w*(Qw-aw-Qs+as_))
    assert sp.expand(old-new)==0
    phi,pw,ps,pww,pws,pss=sp.symbols('phi pw ps pww pws pss')
    ell=ps-pw
    K=phi+2*(w-s)*ell+4*w*s*(pss-2*pws+pww)
    f=phi**2; fw=2*phi*pw; fs=2*phi*ps
    fww=2*pw**2+2*phi*pww; fws=2*pw*ps+2*phi*pws; fss=2*ps**2+2*phi*pss
    l=fs-fw
    Delta=f*(f+(w-s)*l+2*w*s*(fss-2*fws+fww))-w*s*l*l
    assert sp.expand(Delta-phi**3*K)==0
    N=f*(fs/2-fw+s*(fss-fws))-s*l*fs/2
    Ms=ps-2*ell-2*s*(pss-pws)
    assert sp.expand(N+phi**3*Ms)==0
    assert sp.cancel((fs/2-w*l*B)/f-(ps-2*w*ell*B)/phi)==0
    print('Arbitrary-jet spray and compact Ricci identities verified.')

R,w,s=ring('w,s', QQ)
N=12

def trunc(p, n=None):
    if n is None: n=N
    return R.from_dict({(i,j):c for (i,j),c in R(p).items() if 2*i+j<=n})
def mul(*args):
    p=R.one
    for a in args: p=trunc(p*a)
    return p

def E(p): return w*p.diff(w)
def D(p): return s*p.diff(s)
def P(p): return trunc(w*p.diff(s))
def A(p): return E(p)-P(p)
def C(p): return trunc(s*A(p))

def Linv(p):
    return R.from_dict({(i,j):c/QQ(4*(i+1)**2*(j+1)*(2*j+3)) for (i,j),c in p.items()})

def clear_residual(H):
    # phi² K⁴(Ric/|y|² - (w+s) phi²); all expressions are polynomial.
    h=H+A(H)
    f=1+w*H
    k=trunc(f+2*(s-w)*h+4*C(h))
    b=-(P(H)+2*(h+D(h)))
    a=mul(P(H),k)+2*mul(w,b,h)
    q=mul(b+A(b),k)-mul(b,A(k))
    m=mul(f,k)
    qD=mul(k,D(q))-2*mul(q,D(k))
    qC=mul(k,C(q))-2*mul(q,C(k))
    aD=mul(m,D(a))-mul(a,D(m))
    aC=mul(m,C(a))-mul(a,C(m))
    result=6*mul(f,f,k,k,q)-2*mul(f,k,k,k,a)\
        +4*mul(f,f,k,k,mul(k,P(b))-mul(b,P(k)))\
        +4*mul(w,f,k,b,mul(k,a)+mul(f,k,b)-mul(f,q))\
        +2*mul(s,mul(k,k,a,a)-mul(f,f,q,q)-mul(f,f,mul(b,k)-q,mul(b,k)-q))\
        +4*(mul(f,f,k,qD)-mul(k,k,aD)+2*mul(b,mul(f,f,qC)-mul(k,aC)))\
        -mul(w+s,f,f,f,f,k,k,k,k)
    return trunc(result)

def run(n=12):
    global N
    N=n
    H=R.zero
    for i in range(1,n+1):
        new=trunc(H+Linv(clear_residual(H)))
        assert trunc(new-H,i-1)==0
        H=new
        print('iteration',i,'residual vanishes through weight',i,flush=True)
        assert trunc(clear_residual(H),i)==0
    assert clear_residual(H)==0
    f=trunc((1+w*H)**2)
    assert f.get((1,1))==QQ(-1,20)
    assert f.get((2,0))==QQ(-29,480)
    for key,c in { (1,3):QQ(7,7200),(2,2):QQ(1721,403200),
                 (3,1):QQ(2003,403200),(4,0):QQ(44633,38707200)}.items():
        if 2*key[0]+key[1]<=n:
            assert f.get(key)==c, (key,f.get(key),c)
    print('Exact iteration and previously known coefficients agree.')

if __name__=='__main__':
    import sys
    identities()
    run(int(sys.argv[1]) if len(sys.argv)>1 else 12)
