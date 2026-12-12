"""Alternative linearized kernel direction and nonlinear compatibility obstruction.
Requires the archived linearized and coordinate-audit scripts in the same folder.
Uses exact rational arithmetic; not a nonlinear existence check.
"""
import sympy as S
from sympy.polys.rings import ring
from sympy.polys.fields import field
from sympy import QQ
from itertools import product
from schur_two_base_coordinate_audit import A,B,C
from schur_two_base_linearized import K,t,rows
from schur_two_base_axial_blocks import mat

old=[sum((QQ(a,d)*t**i for i,a in enumerate(l)),K.zero)
     for l,d in [(A,2934867801600),(B,1467433900800),(C,83853365760)]]
new=[
    (18169761120*t**12-144128393850*t**11+398088414780*t**10-340127766770*t**9-348039409309*t**8+720590296999*t**7-93728305997*t**6-360162534105*t**5+50600499217*t**4+111860559855*t**3+10941052933*t**2+8468069071*t+5200637656)/(150931526400*(t*t-2*t-1)),
    (18169761120*t**11-125958632730*t**10+266289501690*t**9-34456694810*t**8-473463366717*t**7+319150915525*t**6+247065039479*t**5-181370889781*t**4-84966015735*t**3+33719752845*t**2+17261218819*t+1637897207)/(75465763200*(t*t-2*t-1)),
    (3633952224*t**10-21557774322*t**9+30532069944*t**8+30348988964*t**7-75569310901*t**6-10017339215*t**5+48840167870*t**4+2141536782*t**3-6188634249*t**2+1850352831*t+771979832)/(30186305280*(t*t-2*t-1))]

def check_linear(fs):
    for i,row in enumerate(rows):
        assert sum((row[3*j+l]*g for j,f in enumerate(fs) for l,g in enumerate([f,f.diff(t),f.diff(t).diff(t)])),K.zero)==int(i==0)

def axial_jets(fs):
    tt=S.Symbol('t')
    A,B,C=[f.as_expr() for f in fs]
    at1=lambda f,n=0:S.diff(f,tt,n).subs(tt,1)
    return [at1(A),at1(A)-at1(A,1),at1(A,2)/2,at1(B),-at1(B,1),at1(C)]

def adjust():
    check_linear(old);check_linear(new)
    print('Both full angular linearized identities verified over Q(t).')
    k=S.Symbol('k')
    a0,a1,a2,b0,b1,c0=[a+k*(b-a) for a,b in zip(axial_jets(old),axial_jets(new))]
    assert a0==-S.Rational(1,8)
    assert S.expand(4*a0-8*a1+2*b0)==0
    tf=S.factor(2*(14*a0*a0-28*a0*a1-56*a0*a2-18*a0*b0-40*a0*b1-18*a0*c0-4*a1*b0+b0*b0))
    assert S.cancel(tf-(17815020014006*k+27545556459529)/762931404799280)==0
    root=-S.Rational(27545556459529,17815020014006)
    assert tf.subs(k,root)==0
    print('Trace-free obstruction:',tf,'cancelling parameter:',root)
    fs=[a+K(root)*(b-a) for a,b in zip(old,new)]
    check_linear(fs)
    return fs

R,X,Y,z,w=ring('X,Y,z,w',QQ)
N=14
cut=lambda p,b=2,n=N:R.from_dict({k:a for k,a in R(p).items() if k[0]+k[1]<=b and k[2]+k[3]<=n})
def mul(*args,b=2,n=N):
    p=R.one
    for a in args:p=cut(p*a,b,n)
    return p
def power1(p,k):
    assert p.get((0,)*4,0)==1
    h=p-1;out=term=R.one
    for i in range(1,20):
        term=mul(term,h)
        if not term:break
        out+=QQ.convert(S.binomial(k,i))*term
    return out
def D(p,i,degree):
    if i<2:return p.diff([z,w][i])
    return degree*p-z*p.diff(z)-w*p.diff(w)

def quadratic_source(fs):
    V,vv=field('v',QQ)
    def coeffs(f,j):
        f=V(f.as_expr().subs(S.Symbol('t'),1/(1+S.Symbol('v'))))*(1+vv)**(1-j)
        P,Q=f.numer,f.denom
        out=[]
        for i in range(8):
            out.append((P.get((i,),0)-sum(Q.get((k,),0)*out[i-k] for k in range(1,i+1)))/Q[(0,)])
        return out
    v=z*z+w*w;x=[1+X,Y];u=cut(x[0]**2+x[1]**2);b=cut(x[0]*z+x[1]*w);y=[z,w,R.one]
    l=R.zero
    for j,f in enumerate(fs):
        l+=cut(u**(2-j)*b**(2*j)*sum((a*v**i for i,a in enumerate(coeffs(f,j))),R.zero))
    L0=power1(1+2*v+v*v/2,S.Rational(1,2))
    g0=[[cut(D(D(L0,i,2),j,1)/2,b=0,n=12) for j in range(3)] for i in range(3)]
    g1=[[cut(D(D(l,i,2),j,1)/2,b=1,n=12) for j in range(3)] for i in range(3)]
    rhs=[cut((sum((y[k]*D(l.diff([X,Y][k]),i,2) for k in range(2)),R.zero)-(l.diff([X,Y][i]) if i<2 else 0))/2,b=1,n=12) for i in range(3)]
    def solve(rhs):
        G=[R.zero]*3;term=rhs
        for k in range(20):
            G=[a+b for a,b in zip(G,term)]
            term=[cut(term[i]-sum((g0[i][j]*term[j] for j in range(3)),R.zero),b=1,n=12) for i in range(3)]
            if not any(term):break
        assert not any(term)
        return G
    G1=solve(rhs);G2=solve([-cut(sum((g1[i][j]*G1[j] for j in range(3)),R.zero),b=1,n=12) for i in range(3)])
    Nmat=lambda G:[[D(G[i],j,2)/2 for j in range(3)] for i in range(3)]
    N1,N2=Nmat(G1),Nmat(G2);tr=lambda N:sum((N[i][i] for i in range(3)),R.zero);t1,t2=tr(N1),tr(N2)
    lin=lambda G,t:cut(sum((G[i].diff([X,Y][i])-y[i]*t.diff([X,Y][i]) for i in range(2)),R.zero),b=0,n=10)
    ric1=lin(G1,t1)
    assert ric1==cut(L0,b=0,n=10)
    ric2=cut(lin(G2,t2)+sum((G1[i]*D(t1,i,1) for i in range(3)),R.zero)-sum((N1[i][j]*N1[j][i] for i,j in product(range(3),repeat=2)),R.zero),b=0,n=10)
    source=mul(cut(u*l-ric2,b=0,n=10),power1(1+2*v+v*v/2,S.Rational(-1,2)),b=0,n=10)
    # Convert to invariant coefficients b^(2j) v^(k-j) at x=(1,0), u=1.
    out=[]
    for k in range(6):
        rem=R.from_dict({ij:a for ij,a in source.items() if ij[2]+ij[3]==2*k})
        for j in range(min(3,k)+1):
            a=rem.get((0,0,2*j,2*(k-j)),0);out.append(a);rem-=a*z**(2*j)*v**(k-j)
        assert not rem,rem
    return S.Matrix(out)

if __name__=='__main__':
    adjusted=adjust()
    M,_,_=mat(4,5)
    assert M.shape==(18,20) and M.rank()==15
    null=M.T.nullspace()
    assert null[0].dot(quadratic_source(old))==-S.Rational(10512211,291157520)
    rhs=S.eye(M.rows)[:,0]
    target=quadratic_source(adjusted)
    vals=[x.dot(target) for x in null]
    assert vals==[0,S.Rational(2027657292999169,356300400280120),-S.Rational(14208323263623043631,224469252176475600)]
    assert [x.dot(rhs) for x in null]==[0,0,-S.Rational(1,3)]
    assert M.row_join(rhs).rank()==16 and M.row_join(rhs).row_join(target).rank()==17
    print('Second-order compatibility values:',vals)
    print('Adjusted tangent cannot extend to order epsilon².')
