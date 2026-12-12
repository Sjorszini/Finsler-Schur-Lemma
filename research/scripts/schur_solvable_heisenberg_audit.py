"""Exact coordinate checks and turning-direction determinant for solvable Heisenberg extension."""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
from itertools import product
n=4
R,*d=ring(','.join('x'+str(i) for i in range(n))+','+','.join('p'+str(i) for i in range(n)),QQ)
zero=(0,)*(2*n)
cut=lambda p,N=4:R.from_dict({k:a for k,a in R(p).items() if sum(k)<=N})
val=lambda p:R(p).get(zero,QQ.zero)
exp=lambda v:sum((cut(v**j)*QQ(1,int(S.factorial(j))) for j in range(5)),R.zero)
def series(v,coef):
    out=R.one; term=R.one
    for j in range(1,5):
        term=cut(term*v);out+=coef(j)*term
    return out
def sqrt1(v):return series(v-1,lambda j:QQ.convert(S.binomial(S.Rational(1,2),j)))
def inv1(v):return series(1-v,lambda j:QQ.one)
def dot(x,y,N=4):return cut(sum((a*b for a,b in zip(x,y)),R.zero),N)
def check(q,c,d2,e,f,A,s,k,ux,uz):
    B=2*A
    x=d[:n];p=[R(v)+z for v,z in zip((q,ux,0,uz),d[n:])];t=x[0]
    P2=cut(exp(-2*A*t)*((p[1]-k*x[2]*p[3]/2)**2+(p[2]+k*x[1]*p[3]/2)**2)+exp(-2*B*t)*p[3]**2)
    P=sqrt1(P2);inv=inv1(P);Delt=p[0]-q*P
    dlt2=cut(Delt*Delt);dlt3=cut(dlt2*Delt);dlt4=cut(dlt3*Delt)
    H=cut(exp(-2*s*t)*cut(P2/2+c*P*Delt+d2*dlt2/2+e*dlt3*inv+f*dlt4))
    Y=[H.diff(d[n+i]) for i in range(n)];Hx=[H.diff(d[i]) for i in range(n)]
    J=[[H.diff(d[n+i]).diff(d[n+j]) for j in range(n)] for i in range(n)]
    M=[[H.diff(d[n+i]).diff(d[j]) for j in range(n)] for i in range(n)]
    G=[cut(dot(J[i],Hx,2)-dot(M[i],Y,2),2) for i in range(n)]
    g0=S.Matrix([[val(J[i][j]) for j in range(n)] for i in range(n)]).inv()
    g0=[[R(QQ.convert(g0[i,j])) for j in range(n)] for i in range(n)]
    dJ=[[cut(J[i][j],1)-val(J[i][j]) for j in range(n)] for i in range(n)]
    g=[[g0[i][j]-sum((g0[i][a]*dJ[a][b]*g0[b][j] for a,b in product(range(n),repeat=2)),R.zero) for j in range(n)] for i in range(n)]
    Gp=[[G[i].diff(d[n+j]) for j in range(n)] for i in range(n)]
    N=[[dot(Gp[i],[g[a][j] for a in range(n)],1)/2 for j in range(n)] for i in range(n)]
    trN=sum((N[i][i] for i in range(n)),R.zero)
    ric=sum(val(G[i].diff(d[i]))-sum(val(Gp[i][j])*val(g[j][a])*val(M[a][i]) for j,a in product(range(n),repeat=2))-val(Y[i])*val(trN.diff(d[i]))+val(Hx[i])*val(trN.diff(d[n+i])) for i in range(n))-sum(val(N[i][j])*val(N[j][i]) for i,j in product(range(n),repeat=2))
    # reduced formula, no use of full-coordinate derivatives
    pp=c;U=d2-c*c;V=q*U/(1-q*pp);k3=6*e-3*pp*U;k4=24*f-3*U*U-4*pp*k3;D=pp+k3/U;D2=1+(k4/U-(D-2*pp)*(D-pp))/U
    ell=A*ux**2+B*uz**2; b=A+B-ell;k2=(ell-A)*(B-ell)
    r=-(D*D+2*D*V-2*D2*U+3*V*V+pp*pp)*ell*ell/4+(-U-V*pp+pp*pp)*ell*b-(D*D+2*D*V+D*pp-2*D2*U+3*V*V+V*pp)*ell*s/2-pp*pp*b*b+(-U-V*pp)*b*s-pp*(D+V+3*pp)*k2+(-D*D-2*D*V-2*D*pp+2*D2*U-3*V*V-2*V*pp+pp*pp)*s*s/4
    B0=(V-pp)/2;N0=(s+A)*pp+(s+ell)*B0
    vp=1+V*(D+pp+V)/U
    extra=s*pp*N0-U*(s+ell)*(s+A+(s+ell)*(vp-1)/2)+2*pp*k2*B0-N0*N0
    m=1-q*pp
    pred=r+extra+m*m*k*k*(uz*uz-ux*ux)/2
    print('exact full-coordinate equality?',ric==pred,'value',float(ric),'difference',ric-pred,flush=True)
    assert ric==pred

def turning():
    p,U,V,D,D2,a,s,ell,T=S.symbols('p U V D D2 a s ell T')
    b=3*a-ell;k2=(ell-a)*(2*a-ell)
    r=-(D*D+2*D*V-2*D2*U+3*V*V+p*p)*ell**2/4+(-U-V*p+p*p)*ell*b-(D*D+2*D*V+D*p-2*D2*U+3*V*V+V*p)*ell*s/2-p*p*b*b+(-U-V*p)*b*s-p*(D+V+3*p)*k2+(-D*D-2*D*V-2*D*p+2*D2*U-3*V*V-2*V*p+p*p)*s*s/4
    B0=(V-p)/2;N0=(s+a)*p+(s+ell)*B0
    Vp=1+V*(D+p+V)/U
    r+=s*p*N0-U*(s+ell)*(s+a+(s+ell)*(Vp-1)/2)+2*p*k2*B0-N0*N0
    R=S.Poly(S.expand(r+T*(ell/a-S.Rational(3,2))),ell)
    d2=(D**2+4*D*V-4*D*p-4*U+6*V**2-4*V*p-6*p*p)/(2*U)
    assert S.simplify(R.nth(2).subs(D2,d2))==0
    C1=S.factor(R.nth(1).subs(D2,d2))
    C0=S.factor(R.nth(0).subs(D2,d2)+6*a*a+4*a*s)
    sub={p:0,U:2*a/(2*a+s),T:4*a*a}
    assert S.simplify(C1.subs(sub))==0 and S.simplify(C0.subs(sub))==0
    diff=lambda z:S.diff(z,p)+D*S.diff(z,U)+Vp*S.diff(z,V)+d2*S.diff(z,D)-2*V*T/U*S.diff(z,T)
    eqs=[S.factor(diff(z).subs(sub)) for z in [C1,C0]]
    mat=S.linear_eq_to_matrix(eqs,[D,V])[0]
    assert S.factor(mat.det())==-(2*a+s)*(30*a*a+37*a*s+12*s*s)
    print('Turning-direction determinant:',S.factor(mat.det()))

if __name__=='__main__':
    check(*map(QQ.convert, [S.Rational(1,3),S.Rational(1,5),S.Rational(3,2),S.Rational(-1,7),S.Rational(1,11),S.Rational(2,3),S.Rational(-2,5),S.Rational(3,7),S.Rational(3,5),S.Rational(4,5)]))
    check(*map(QQ.convert, [S.Rational(-2,3),S.Rational(-1,4),S.Rational(4,3),S.Rational(1,7),S.Rational(-1,11),S.Rational(-3,4),S.Rational(1,3),S.Rational(2,5),S.Rational(4,5),S.Rational(3,5)]))
    turning()
