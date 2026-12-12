"""Independent exact primal-coordinate check of the compact indicatrix Ricci trace."""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
from itertools import product
R,*d=ring('dt,dx1,dx2,dy0,dy1,dy2',QQ)
zero=(0,)*6
cut=lambda p,N=4:R.from_dict({k:a for k,a in R(p).items() if sum(k)<=N})
val=lambda p:R(p).get(zero,QQ.zero)
def mul(*args,N=4):
    v=R.one
    for p in args:v=cut(v*p,N)
    return v
def inv(p,N=4):
    c=val(p);h=1-p/c;v=R.one;term=R.one
    for _ in range(N):term=cut(term*h,N);v+=term
    return v/c

def check(p0,c0,cd,cdd,a,ad,K,odd=False):
    z=d[0];x1,x2=d[1:3]
    Y=[R(v)+h for v,h in zip((p0,1,0),d[3:])]
    mshape=(1-p0*p0)*(1+c0*(p0 if odd else p0*p0));A0=1/mshape
    A=A0*(1+a*z+(ad+a*a)*z*z/2);c=c0+cd*z+cdd*z*z/2
    norm2=cut((Y[1]**2+Y[2]**2)*inv((1+K*(x1*x1+x2*x2)/4)**2))
    F=R.one
    def eq(F):
        U=cut(Y[0]*inv(F))
        return mul(F,F,A,1-cut(U*U),1+mul(c,U if odd else cut(U*U)))-norm2
    P=S.Symbol('p')
    M0=S.Rational(A0)*(1-P**2)*(1+S.Rational(c0)*(P if odd else P**2))
    der=QQ.convert((2*M0-P*S.diff(M0,P)).subs(P,S.Rational(p0)))
    for n in range(1,5):F-=cut(eq(F),n)/der
    assert eq(F)==0
    L=cut(F*F)
    g=[[cut(L.diff(d[3+i]).diff(d[3+j])/2,2) for j in range(3)] for i in range(3)]
    rhs=[cut((sum((Y[k]*L.diff(d[k]).diff(d[3+i]) for k in range(3)),R.zero)-L.diff(d[i]))/2,2) for i in range(3)]
    g0=S.Matrix([[val(g[i][j]) for j in range(3)] for i in range(3)]).inv()
    G=[R.zero]*3
    for n in range(3):
        res=[cut(rhs[i]-sum((g[i][j]*G[j] for j in range(3)),R.zero),n) for i in range(3)]
        assert all(all(sum(key)==n for key in p) for p in res)
        G=[G[i]+sum((R(QQ.convert(g0[i,j]))*res[j] for j in range(3)),R.zero) for i in range(3)]
    N=[[G[i].diff(d[3+j])/2 for j in range(3)] for i in range(3)]
    trN=sum((N[i][i] for i in range(3)),R.zero)
    ric=sum(val(G[i].diff(d[i]))-val(Y[i])*val(trN.diff(d[i]))+val(G[i])*val(trN.diff(d[3+i])) for i in range(3))-sum(val(N[i][j])*val(N[j][i]) for i,j in product(range(3),repeat=2))
    p,c,a1,b1,aa,bb=S.symbols('p c a b aa bb')
    M=(1-p*p)*(1+c*(p if odd else p*p));Mp=S.diff(M,p);Mpp=S.diff(Mp,p)
    B=M-p*Mp/2;D=Mp**2/4-M*Mpp/2
    Mt=a1*M+b1*S.diff(M,c)
    Z=S.cancel((M*(p*S.diff(Mt,p)-Mt)/2-p*Mp*Mt/4)/D)
    def W(f):return p*(b1*S.diff(f,c)+aa*S.diff(f,a1)+bb*S.diff(f,b1))+Z*S.diff(f,p)
    def logW(f):return S.cancel(W(f)/f)
    L1=S.cancel(Z/p+(logW(D)-logW(M)-logW(B))/2)
    L2=S.cancel((logW(B)-logW(M))/2)
    subs=dict(zip([p,c,a1,b1,aa,bb],map(S.Rational,[p0,c0,a,cd,ad,cdd])))
    pred=S.cancel((-W(L1)-L1**2-W(L2)-L2**2+S.Rational(K*A0)*M).subs(subs))
    assert pred==S.Rational(ric),(pred,ric)
    print('Exact primal coordinate check','odd' if odd else 'even','K',K,'p',p0,'Ric',float(ric),flush=True)

if __name__=='__main__':
    check(*map(QQ.convert,[S.Rational(3,5),S.Rational(1,5),S.Rational(1,7),S.Rational(-2,9),S.Rational(1,3),S.Rational(2,7),S.Rational(1)]))
    check(*map(QQ.convert,[S.Rational(-2,5),S.Rational(1,5),S.Rational(-1,7),S.Rational(2,9),S.Rational(-1,3),S.Rational(2,7),S.Rational(0)]),odd=True)
