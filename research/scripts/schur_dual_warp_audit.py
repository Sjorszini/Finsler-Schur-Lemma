"""Exact Hamiltonian curvature for the anisotropic warp and separable co-sphere tests."""
import sympy as S
p=S.symbols('p0:3');r2=sum(i*i for i in p);n=3
c,a,b,s=S.symbols('c a b s')

def ric(h,pt,cache):
    # H(t,p)=exp(-2st) h(p0,exp(-at)p1,exp(-bt)p2)
    z=dict(zip(p,map(S.Rational,pt)))
    if 'H' not in cache:
        Dt=lambda f:-2*s*f-a*p[1]*S.diff(f,p[1])-b*p[2]*S.diff(f,p[2])
        Ht=S.cancel(Dt(h)); Htt=S.cancel(Dt(Ht));cache['H']=[h,Ht,Htt]
    Hs=cache['H']
    def d(k,*inds):
        key=k,tuple(sorted(inds))
        if key not in cache:cache[key]=S.diff(Hs[k],*[p[i] for i in key[1]]) if inds else Hs[k]
        return S.cancel(cache[key].subs(z))
    J=S.Matrix(n,n,lambda i,j:d(0,i,j));g=J.inv()
    Y=S.Matrix([d(0,i) for i in range(n)])
    T=[S.Matrix(n,n,lambda i,j:d(0,i,j,k)) for k in range(n)]
    Ht=d(1); X=S.Matrix([d(1,i) for i in range(n)])
    Jt=S.Matrix(n,n,lambda i,j:d(1,i,j));Ht2=d(2)
    Xt=S.Matrix([d(2,i) for i in range(n)])
    Tt=[S.Matrix(n,n,lambda i,j:d(1,i,j,k)) for k in range(n)]
    F=[S.Matrix(n,n,lambda i,j:d(0,i,j,k,0)) for k in range(n)]
    M=S.Matrix.hstack(*[T[k][:,0]*Ht+J[:,0]*X[k]-J[0,k]*X-Y[0]*Jt[:,k] for k in range(n)])
    N=M*g/2
    Gt=Jt[:,0]*Ht+J[:,0]*Ht2-X[0]*X-Y[0]*Xt
    Mt=S.Matrix.hstack(*[Tt[k][:,0]*Ht+T[k][:,0]*Ht2+Jt[:,0]*X[k]+J[:,0]*Xt[k]-Jt[0,k]*X-J[0,k]*Xt-X[0]*Jt[:,k]-Y[0]*S.Matrix([d(2,i,k) for i in range(n)]) for k in range(n)])
    M0=S.Matrix.hstack(*[F[k][:,0]*Ht+T[k][:,0]*X[0]+T[0][:,0]*X[k]+J[:,0]*Jt[k,0]-T[0][0,k]*X-J[0,k]*Jt[:,0]-J[0,0]*Jt[:,k]-Y[0]*Tt[0][:,k] for k in range(n)])
    trt=S.trace((Mt*g-M*g*Jt*g)/2)
    tr0=S.trace((M0*g-M*g*T[0]*g)/2)
    R=Gt[0]-(M*g*X)[0]-Y[0]*trt+Ht*tr0-S.trace(N*N)
    return S.cancel(R/(2*d(0)))

def warp():
    h=(r2+c*p[1]**2*p[2]**2/r2)/2; cache={}
    C=ric(h,(1,0,0),cache)
    assert S.expand(C+a*a+a*s+b*b+b*s)==0
    P=a*a*c+a*b*c+a*b+3*a*c+a-b*b*c-b*b+2*c+1
    R=2*a*a*c*c-2*a*a*c+3*a*b*c*c+8*a*b*c+4*a*b+6*a*c*c+2*a*c+4*a-b*b*c*c-4*b*b*c-4*b*b+2*b*c*c+4*b*c+4*c*c+4*c+4
    Q=P.xreplace({a:b,b:a});T=R.xreplace({a:b,b:a})
    for pt,num,den in [((0,1,0),P,c+1),((0,0,1),Q,c+1),((1,1,0),R,2*(c+2)**2),((1,0,1),T,2*(c+2)**2)]:
        assert S.cancel((ric(h,pt,cache)-C).subs(s,1)+num/den)==0
        print('Residual at',pt,'verified',flush=True)
    fac=(2*c+1)*(a+b)+3*c+1
    assert S.expand(P-Q-(a-b)*fac)==0
    assert list(S.groebner([P,Q,R,T,fac],a,b,c))==[a+b-c+1,b*b-b*c+b-c,c*c+c]
    assert S.factor(P.subs(b,a))==(a+1)*(a*c+2*c+1)
    assert S.expand(R.subs(b,a)-2*(a+1)*(2*a*c*c+a*c+2*c*c+2*c+2))==0
    assert S.factor(R.subs(b,a).subs(c,-1/(a+2)))==2*(a+1)*(a*a+6*a+6)/(a+2)**2
    test=(ric(h,(0,1,1),cache)-C).subs(s,1)
    num=S.cancel(-test*8*(c-4)*(c+4)*(3*c-4))
    actual=S.simplify(num.subs({a:-3-S.sqrt(3),b:-3-S.sqrt(3),c:(S.sqrt(3)-1)/2}))
    assert actual==-4335-S.Rational(4981,2)*S.sqrt(3)
    print('Anisotropic warp elimination and final nonzero residual verified.',flush=True)

def separable():
    b,q,d,e,K,n=S.symbols('b q d e K n', nonzero=True)
    g,j=S.symbols('g j')
    h=q+g*q*q+j*q**3
    A=1-b*h;B=1-b*(h-q*S.diff(h,q))
    C=(S.diff(h,q)+2*q*S.diff(h,q,2))*A+b*q*S.diff(h,q)**2
    logder=lambda x:S.diff(x,b)/x
    v=(logder(B)-1/b)/2;u=v+(logder(A)-logder(C))/2
    F=logder(B)-logder(A)/2
    term=lambda x:-e*x+d*d*(-S.diff(x,b)-x*x+x*F)
    lam=(n-1)*(e/(2*b)-3*d*d/(4*b*b))
    cut=lambda x:S.series(x,q,0,2).removeO().expand()
    v,u,F=map(cut,(v,u,F))
    residual=cut(term(u)+(n-2)*term(v)+(n-2)*K*q*b*b*S.diff(h,q)**2/A-lam*B**2/A)
    assert residual.coeff(q,0)==0
    assert S.factor(residual.coeff(q,1)-(n-2)*(2*K*b**3-b*e+d*d)/(2*b))==0
    print('Separable co-sphere coefficient verified.',flush=True)

if __name__=='__main__':
    separable()
    warp()
