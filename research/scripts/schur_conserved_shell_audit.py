"""Exact canonical Hamiltonian checks for additive optical and magnetic co-spheres.
Uses Heefer's full spray. Requires SymPy only.
"""
import sympy as s
from sympy.polys.rings import ring
from sympy import QQ
from itertools import product

def audit(n, magnetic, d=None, curvature=0):
    R,*z=ring(','.join('x%d'%i for i in range(n))+','+','.join('p%d'%i for i in range(n)),QQ)
    x=z[:n]; dp=z[n:]; d=n-1 if d is None else d; zero=(0,)*(2*n)
    assert not magnetic or d==n-1
    cut=lambda f,k=4:R.from_dict({ij:a for ij,a in R(f).items() if sum(ij)<=k})
    val=lambda f:R(f).get(zero,QQ.zero)
    def inv(f,k=4):
        a=val(f); b=1-f/a; out=term=R.one
        for i in range(k):term=cut(term*b,k);out+=term
        return out/a
    def dot(v,w,k=4):return cut(sum((a*b for a,b in zip(v,w)),R.zero),k)
    if magnetic:
        p0=[QQ(1),QQ(1,2)]+[QQ(1,3)]*(d-2)+[QQ(2,3)]
    else:
        p0=([QQ(1),QQ(1,2)]+[QQ(1,3)]*max(0,d-2))[:d]+[QQ(1,2)]+[QQ(1,3)]*(n-d-1)
    p=[R(a)+b for a,b in zip(p0,dp)]
    omega=[R.zero]*d
    J0=s.zeros(d); divJ=s.zeros(d,1)
    if magnetic:
        omega[0]=-x[1]/2;omega[1]=x[0]/2+x[0]**2/6
        J0[0,1]=1;J0[1,0]=-1;divJ[1]=s.Rational(1,3)
        if d>=4:
            omega[2]=-2*x[3]/3;omega[3]=2*x[2]/3
            J0[2,3]=s.Rational(4,3);J0[3,2]=-s.Rational(4,3)
    pi=[p[i]-p[-1]*omega[i] for i in range(d)]
    U=cut(dot(pi,pi)*(1+curvature*dot(x[:d],x[:d])/4)**2); q=dot(p[d:],p[d:])
    if magnetic:
        H=cut((U+q+q*q*inv(U+q)/10)/2)
    else:
        # unit co-sphere |p_x|²=A(x)-q-q²/3, at chosen unit covector
        A=val(U)+val(q)+val(q)**2/3+sum((QQ(i+1,7)*x[i]+QQ(i+2,11)*x[i]**2/2 for i in range(d)),R.zero)+(x[0]*x[1]/9 if d>1 else 0)
        # implicit K²=t: U=A*t-q-q²/(3t); multiply by t.
        t=R.one;der=val(2*A-U-q)
        for k in range(1,5):t-=cut(A*t*t-(U+q)*t-q*q/3,k)/der
        assert cut(A*t*t-(U+q)*t-q*q/3)==0
        H=t/2
    Y=[H.diff(dp[i]) for i in range(n)]; Hx=[H.diff(x[i]) for i in range(n)]
    J=[[H.diff(dp[i]).diff(dp[j]) for j in range(n)] for i in range(n)]
    Hpx=[[H.diff(dp[i]).diff(x[j]) for j in range(n)] for i in range(n)]
    G=[cut(dot(J[i],Hx,2)-dot(Hpx[i],Y,2),2) for i in range(n)]
    gm=s.Matrix([[val(J[i][j]) for j in range(n)] for i in range(n)]).inv()
    g0=[[R(QQ.convert(gm[i,j])) for j in range(n)] for i in range(n)]
    dJ=[[cut(J[i][j],1)-val(J[i][j]) for j in range(n)] for i in range(n)]
    g=[[g0[i][j]-sum((g0[i][a]*dJ[a][b]*g0[b][j] for a,b in product(range(n),repeat=2)),R.zero) for j in range(n)] for i in range(n)]
    Gp=[[G[i].diff(dp[j]) for j in range(n)] for i in range(n)]
    N=[[dot(Gp[i],[g[a][j] for a in range(n)],1)/2 for j in range(n)] for i in range(n)]
    trN=sum((N[i][i] for i in range(n)),R.zero)
    ric=sum(val(G[i].diff(x[i]))-sum(val(Gp[i][j])*val(g[j][a])*val(Hpx[a][i]) for j,a in product(range(n),repeat=2))-val(Y[i])*val(trN.diff(x[i]))+val(Hx[i])*val(trN.diff(dp[i])) for i in range(n))-sum(val(N[i][j])*val(N[j][i]) for i,j in product(range(n),repeat=2))
    if magnetic:
        # kappa=s*H_P/P = s*(1-s^4/(10*(P²+s²)^2)).
        kap=cut(p[-1]*(1-cut(q*q*inv(U+q)**2)/10),1)
        v=s.Matrix([val(y) for y in Y[:d]]);k=val(kap)
        grad=s.Matrix([[val(kap.diff(j)) for j in dp]])*gm
        kU=(grad[:,:d]*v)[0]/(2*v.dot(v));kw=grad[0,d]
        pred=-k*(divJ.dot(v))+(k*kU-kw/2)*(J0*v).dot(J0*v)+k*k*sum(i*i for i in J0)/4
    else:
        A0=val(A);q0=val(q);h=A0-q0-q0*q0/3;b=1+2*q0/3;c=b+4*q0/3;f=h+q0*b;T=h*c+q0*b*b;C=c/T;RR=1/f**2
        ell=s.Matrix([val(A.diff(i)) for i in x[:d]]);Hess=s.Matrix([[val(A.diff(i).diff(j)) for j in x[:d]] for i in x[:d]])
        vv=s.Matrix([val(i) for i in Y[:d]]);av=ell.dot(vv)
        pred=-RR*s.trace(Hess)/2+(C/2-(n-1)/(2*f))*vv.dot(Hess*vv)+RR*(3*C-(n-1)/f)*ell.dot(ell)/4+3*((n-1)/f**2-C*C)*av*av/4
    vv=s.Matrix([val(i) for i in Y[:d]])
    pred+=(d-1)*curvature*vv.dot(vv)
    assert s.cancel(ric-pred)==0,(n,magnetic,ric,pred)
    print(n,'magnetic' if magnetic else 'additive', 'horizontal dim',d,'base curvature',curvature,'exact Ricci match:',ric,flush=True)
if __name__=='__main__':
    for n in (3,5):
        audit(n,False);audit(n,True)
    audit(3,False,curvature=QQ(2,7));audit(5,True,curvature=QQ(2,7))
    audit(5,False,d=2,curvature=QQ(2,7));audit(5,False,d=1)
    q,A,b0,b1,N,aa,ap=s.symbols('q A b0 b1 N aa ap', nonzero=True)
    h=A-b0*q-b1*q*q/2;b=b0+b1*q;c=b+2*q*s.diff(b,q);f=h+q*b;C=c/(h*c+q*b*b)
    expr=-aa/2+h*(C-N/f)*aa/2+(3*C-N/f)*ap**2/4+3*h*(N/f**2-C*C)*ap**2/4
    assert s.cancel(expr.subs(q,0)+N*(A*aa-ap**2)/(2*A))==0
    assert s.cancel(s.diff(expr,q).subs(q,0)-b0*(N-1)*(2*A*aa-3*ap**2)/(4*A**2))==0
    print('One-horizontal-dimensional Taylor coefficients verified.')
