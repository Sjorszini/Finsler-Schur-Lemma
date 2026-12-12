"""Exact planar third-order admissible jet and fourth-order obstruction.
Uses the full-spray Jacobi trace on the unit dual co-sphere. SymPy only.
All coefficients except printed decimal root approximations are exact.
"""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
R,z,d,t=ring('z,d,t',QQ); dz=1-z*z

def cut(p,n=2):
    return R.from_dict({ij:c for ij,c in R(p).items() if ij[2]<=n})
def mul(*args,n=2):
    p=R.one
    for a in args:p=cut(p*a,n)
    return p
def inv1(p,n=2):
    assert cut(p,0)==1
    h=1-p;v=R.one;term=R.one
    for _ in range(n):
        term=mul(term,h,n=n);v+=term
    return v
def T(H):
    return z*H.diff(z)-z*z*dz*H.diff(z).diff(z)/2-(1+z*z)*H
def fp(f):
    return sum((R.from_dict({(0,j,k):c/(i-1)}) for (i,j,k),c in f.items()),R.zero)
def coeff(f,i):
    return R.from_dict({(0,j,k):c for (ii,j,k),c in f.items() if ii==i})
def lam_turn(f):return coeff(f,2)-coeff(f,0)
def solve(f):
    # T H=f, H2=0. Solve from highest degree and then constant term.
    H=R.zero
    assert coeff(f,0)==coeff(f,2) and fp(f)==0
    rem=f
    for i in range(f.degree(z),5,-2):
        j=i-2
        term=coeff(rem,i)*z**j/(QQ(j*(j-1),2)-1)
        H+=term;rem-=T(term)
    H-=coeff(rem,0)
    assert T(H)==f
    return H
def Q(u):
    u1=u.diff(z);u2=u1.diff(z);u3=u2.diff(z)
    return (3*z*z*dz**2*u2*u2/4+z*dz**2*u*u3
            +(2*z**4-3*z*z/2-QQ(1,2))*u*u2
            +(1+z**4/2)*u1*u1-(2*z**3+z)*u*u1
            +3*(z**3-z)*u1*u2/2+2*u*u)
def Rjet(u,H,J=0,n=1):
    A=1+t*u+t*t*H/2+t**3*J/6
    P=z*A+dz*A.diff(z)
    B=A-z*A.diff(z)+dz*A.diff(z).diff(z)
    M=A-z*A.diff(z)
    def W(f,order=n+1):
        return cut(mul(P,f.diff(t),n=order)-mul(dz,A.diff(t),f.diff(z),n=order),order)
    def logW(f):
        return mul(W(f),inv1(f,n+1),n=n+1)
    lA=logW(A);lB=logW(B);lM=logW(M)
    l1=-(lA+lB)/2-z*cut(A.diff(t),n+1)
    l2=(lA-lM)/2-z*cut(A.diff(t),n+1)
    WP=W(P);num=W(WP,n)+mul(2,WP,l1,n=n)
    # Exact division by P, whose constant t coefficient is z.
    out=R.zero
    for j in range(n+1):
        rem=cut(num-mul(P,out,n=n),j)
        r=R.from_dict({(i,k,jj):c for (i,k,jj),c in rem.items() if jj==j})
        assert all(i>0 for (i,k,jj) in r)
        out+=r.exquo(z)
    return cut(out+W(l1+l2,n)+mul(l1,l1,n=n)+mul(l2,l2,n=n),n)
def tcoef(f,j):
    return R.from_dict({(i,k,0):c for (i,k,jj),c in f.items() if jj==j})

if __name__=='__main__':
    # Reproduce the earlier failing second-order jet.
    u=1+QQ(147,11)*z**4
    Q0=Q(u);lam=lam_turn(Q0)
    assert lam==QQ(2624,11) and fp(Q0)==lam
    H=solve(-lam-Q0)
    assert H==QQ(2646,11)-294*z**4+QQ(139944,121)*z**6-QQ(124852,121)*z**8
    Rj=Rjet(u,H);assert tcoef(Rj,0)==-lam
    K=tcoef(Rj,1)
    assert lam_turn(K)==QQ(6448302,121)
    assert fp(K)==-QQ(9364497408,951665)
    print('Previous incompatible third-order data reproduced.')

    C=105105-12012*d;A=7865+22100*d+18340*d*d
    u=A+C*z**4+C*d*z**6
    Q0=Q(u);lam=lam_turn(Q0);assert fp(Q0)==lam
    H=solve(-lam-Q0)
    K=tcoef(Rjet(u,H),1)
    res=fp(K)-lam_turn(K)
    q=(109919918342640*d**5+109095358224656*d**4
       +34177820144936*d**3+577768609387320*d**2
       +677342856285095*d+235973916288825)
    assert res==6006*(4*d-35)*q/1615
    lam1=lam_turn(K)
    assert lam==-40*(3668*d*d+4420*d+1573)*(4585*d*d+32552*d-234520)
    assert lam1==-270270*(4*d-35)*(3668*d*d+4420*d+1573)*(458500*d**3+204040*d*d-439491*d+1742455)
    ds=S.Symbol('d');qe=q.as_expr()
    assert qe.subs(ds,S.Rational(-1652,1000))<0<qe.subs(ds,S.Rational(-1651,1000))
    assert S.gcd(lam.as_expr(),qe)==1 and S.gcd(lam1.as_expr(),qe)==1
    print('Compatible third-order data with nonzero lambda and lambda prime.')
    print('Compatibility polynomial:',S.factor(res.as_expr()))

    # Work in the quotient ring over the algebraic root.
    mod=lambda x:x.rem(q)
    K=mod(K);lam1=mod(lam1)
    J=mod(solve(-lam1-K))
    assert mod(T(J)+K+lam1)==0
    print('J degree',J.degree(z),'terms',len(J),flush=True)
    oldcut=cut
    def cut(p,n=2):return mod(oldcut(p,n))
    Rj=Rjet(mod(u),mod(H),J,n=2)
    assert mod(tcoef(Rj,0)+lam)==0 and mod(tcoef(Rj,1)+lam1)==0
    K2=mod(tcoef(Rj,2))
    res2=mod(fp(K2)-lam_turn(K2))
    print('Fourth-order compatibility remainder:',res2,flush=True)
    assert S.gcd(res2.as_expr(),qe)==1
    print('No extension of these third-order data to fourth order.')
