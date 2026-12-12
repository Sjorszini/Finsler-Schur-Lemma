"""Independent algebraic cross-checks of the compact scalar-majorant proof.
Run with Python and SymPy. All equalities are exact over Q.
"""
import sympy as sp
from sympy.polys.rings import ring
from sympy import QQ, Matrix

def mo_zhou():
    # Mo-Zhou Prop. 5.2, arXiv:1202.4543v4, p.14, n=3.
    w,s,z=sp.symbols('w s z')
    a,B=sp.Function('a')(w,s),sp.Function('B')(w,s)
    Dz=lambda f:sp.diff(f,z)+2*z*(sp.diff(f,s)-sp.diff(f,w))
    Pr=z*(a-B); Q=B
    R1=2*Q-2*z*sp.diff(Pr,w)-Dz(Pr)+2*w*Dz(Pr)*Q+Pr**2+2*z*Pr*Q
    R3=4*sp.diff(Q,w)-Dz(Dz(Q))-2*z*Dz(sp.diff(Q,w))+2*w*Q*Dz(Dz(Q))+4*Q**2-w*Dz(Q)**2-2*z*Q*Dz(Q)
    Z=B+w*(sp.diff(B,w)-sp.diff(B,s))-a
    R=2*(3*Z+2*s*sp.diff(Z,s))+4*a+4*w*sp.diff(B,s)+4*w*B*(B-Z)-2*s*(Z**2+2*a*Z+(B-Z-a)**2)+8*B*s*w*(sp.diff(Z,w)-sp.diff(Z,s))
    expr=sp.Poly(sp.expand(2*R1+w*R3-R),z).rem(sp.Poly(z*z-s,z)).as_expr()
    assert sp.expand(expr)==0
    print('Mo-Zhou equation 2 R1+w R3 agrees identically for arbitrary a,B jets.')

R,*d=ring('dx1,dx2,dx3,dy1,dy2,dy3',QQ)
zero=(0,)*6

def cut(p,n):
    return R.from_dict({k:a for k,a in R(p).items() if sum(k)<=n})
def inv(p,n):
    p=cut(p,n); c=p[zero]; h=1-p/c
    v=R.one; term=R.one
    for _ in range(n):
        term=cut(term*h,n); v+=term
    return v/c
def dot(x,y,n=4):
    return cut(sum((a*b for a,b in zip(x,y)),R.zero),n)

S,W,T=ring('w,s',QQ)
H=QQ(1,7)+W/5-T/9+W*T/11+W**2/13+T**2/17

def check(x0,y0):
    x=[R(a)+b for a,b in zip(x0,d[:3])]
    y=[R(a)+b for a,b in zip(y0,d[3:])]
    r2=dot(y,y); zraw=dot(x,y)
    s=cut(zraw*zraw*inv(r2,4),4); w=dot(x,x)-s
    def ev(p,n):
        return cut(sum((cut(w**i*s**j,n)*a for (i,j),a in p.items()),R.zero),n)
    phi=1+cut(w*ev(H,4),4); L=cut(r2*phi*phi,4)
    g=[[cut(L.diff(d[3+i]).diff(d[3+j])/2,2) for j in range(3)] for i in range(3)]
    # g G = (y^k L_{x^k y^i}-L_{x^i})/2. Solve degree by degree.
    rhs=[cut((sum((y[k]*L.diff(d[k]).diff(d[3+i]) for k in range(3)),R.zero)-L.diff(d[i]))/2,2) for i in range(3)]
    g0=Matrix([[g[i][j].get(zero,0) for j in range(3)] for i in range(3)])
    g0i=g0.inv()
    G=[R.zero]*3
    for n in range(3):
        res=[cut(rhs[i]-sum((g[i][j]*G[j] for j in range(3)),R.zero),n) for i in range(3)]
        assert all(all(sum(key)==n for key in p) for p in res)
        G=[G[i]+sum((R(QQ.convert(g0i[i,j]))*res[j] for j in range(3)),R.zero) for i in range(3)]
    N=[[G[i].diff(d[3+j])/2 for j in range(3)] for i in range(3)]
    trN=sum((N[i][i] for i in range(3)),R.zero)
    val=lambda p:p.get(zero,QQ.zero)
    ric=sum(val(G[i].diff(d[i]))-val(y[i])*val(trN.diff(d[i]))+val(G[i])*val(trN.diff(d[3+i])) for i in range(3))-sum(val(N[i][j])*val(N[j][i]) for i in range(3) for j in range(3))
    # Now compute the manuscript spray separately.
    ep=lambda p:W*p.diff(W)
    dp=lambda p:T*p.diff(T)
    pp=lambda p:W*p.diff(T)
    ap=lambda p:ep(p)-pp(p)
    cp=lambda p:T*ap(p)
    h=H+ap(H)
    ph=1+W*H; K=ph+2*(T-W)*h+4*cp(h)
    B=cut(-ev(pp(H)+2*(h+dp(h)),2)*inv(ev(K,2),2),2)
    a=cut((ev(pp(H),2)+2*w*B*ev(h,2))*inv(ev(ph,2),2),2)
    Gred=[cut(2*((a-B)*zraw*y[i]+B*r2*x[i]),2) for i in range(3)]
    assert G==Gred,(x0,y0)
    print('full coordinate spray jets agree; Ricci=',float(ric),'at',x0,y0,flush=True)
    # Independently evaluate the compact curvature formula.
    ww,ss=sp.symbols('w s'); Hs=H.as_expr(ww,ss)
    A=lambda p:ww*(sp.diff(p,ww)-sp.diff(p,ss))
    P=lambda p:ww*sp.diff(p,ss)
    D=lambda p:ss*sp.diff(p,ss)
    C=lambda p:ss*A(p)
    hs=Hs+A(Hs); phs=1+ww*Hs
    Bs=-(P(Hs)+2*(hs+D(hs)))/(phs+2*(ss-ww)*hs+4*C(hs))
    aa=(P(Hs)+2*ww*Bs*hs)/phs
    Z=Bs+A(Bs)-aa
    sub={ww:sp.Rational(val(w)),ss:sp.Rational(val(s))}
    b0, a0, z0 = [p.subs(sub) for p in (Bs,aa,Z)]
    red=2*(3*z0+2*D(Z).subs(sub))+4*a0+4*P(Bs).subs(sub)+4*sub[ww]*b0*(b0-z0)-2*sub[ss]*(z0**2+2*a0*z0+(b0-z0-a0)**2)+8*b0*C(Z).subs(sub)
    assert red*sp.Rational(val(r2))==sp.Rational(ric)
    print('reduced Ricci agrees exactly.',flush=True)

if __name__=='__main__':
    mo_zhou()
    for x,y in [
        ([QQ(1,4),QQ(1,3),QQ(-1,5)],[QQ(2),QQ(1),QQ(-1)]),
        ([QQ(1,3),QQ(0),QQ(0)],[QQ(2),QQ(0),QQ(0)]),
        ([QQ(0),QQ(1,3),QQ(0)],[QQ(2),QQ(0),QQ(0)]),
        ([QQ(0),QQ(0),QQ(0)],[QQ(1),QQ(1),QQ(2)])]:
        check(x,y)

