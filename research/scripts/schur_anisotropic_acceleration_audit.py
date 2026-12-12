"""Exact checks for the anisotropic acceleration operator and turning compatibility."""
import sympy as s
def factorization():
    q,th=s.symbols('q th', real=True)
    k=s.Function('k')(q,th); psi=s.Function('psi')(q,th)
    a=s.diff(k,q); r=s.diff(a,q); b=s.diff(a,th)
    c=k-q*a+s.diff(k,th,2); D=r*c-b*b
    def T(h):
        return a*s.diff(h,q)-r*h-a*a*(c*s.diff(h,q,2)-2*b*s.diff(h,q,th)+r*(h-q*s.diff(h,q)+s.diff(h,th,2)))/(2*D)+a*h*s.diff(D,q)/(2*D)
    assert s.cancel(2*D*T(a*psi)+a**3*(c*s.diff(psi,q,2)-2*b*s.diff(psi,q,th)+r*(psi-q*s.diff(psi,q)+s.diff(psi,th,2))))==0
    print('Arbitrary anisotropic jet factorization passed.')
    z=s.symbols('z', real=True); A=s.Function('H')(z,th)
    k0=1/s.sqrt(1-z*z); az=z; rr=(1-z*z)**s.Rational(3,2)
    cc=s.sqrt(1-z*z); D0=rr*cc
    Dq=lambda f:s.diff(f,z)*(1-z*z)**s.Rational(3,2)
    h=k0*A
    Te=az*Dq(h)-rr*h-az**2/2*(Dq(Dq(h))/rr+(h-(z*k0)*Dq(h)+s.diff(h,th,2))/cc)+az*h*Dq(D0)/(2*D0)
    expected=z*s.diff(A,z)-z*z/2*((1-z*z)*s.diff(A,z,2)+s.diff(A,th,2)/(1-z*z))-(1+z*z)*A
    assert s.simplify(Te-expected)==0
    B=s.Function('B')(z,th)
    assert s.simplify(expected.xreplace({A:z*B,s.diff(A,z):s.diff(z*B,z),s.diff(A,z,2):s.diff(z*B,z,2),s.diff(A,th,2):s.diff(z*B,th,2)})+z**3/2*((1-z*z)*s.diff(B,z,2)-2*z*s.diff(B,z)+s.diff(B,th,2)/(1-z*z)+2*B))==0
    print('Euclidean compact operator and spherical Laplacian factorization passed.')

def turning():
    u,th=s.symbols('u th')
    f,r,d,e,j,h0=[s.Function(n)(th) for n in ('f','r','d','e','j','h0')]
    k=f+r*u*u/2+d*u**3/6+e*u**4/24
    h=h0; a=s.diff(k,u);rv=s.diff(a,u);b=s.diff(a,th)
    c=k-(u+j)*a+s.diff(k,th,2);D=rv*c-b*b
    N=2*D*(a*s.diff(h,u)-rv*h)-a*a*(c*s.diff(h,u,2)-2*b*s.diff(h,u,th)+rv*(h-(u+j)*s.diff(h,u)+s.diff(h,th,2)))+a*h*s.diff(D,u)
    N=s.expand(N);D=s.expand(D);D0=D.coeff(u,0)
    T0=-r*h0
    T1=s.factor((N.coeff(u,1)/2-D.coeff(u,1)*T0)/D0)
    T2=s.factor((N.coeff(u,2)/2-D.coeff(u,1)*T1-D.coeff(u,2)*T0)/D0)
    c0=f+s.diff(f,th,2)
    assert s.simplify(T1+h0*(d+j*r*r/c0)/2)==0
    T2=s.factor(T2.subs(d,-j*r*r/c0))
    expected=-(2*r*r*h0+r*r*s.diff(h0,th,2)-r*s.diff(r,th,2)*h0+2*s.diff(r,th)**2*h0)/(2*c0)
    assert s.simplify(T2-expected)==0
    S=s.Symbol('S')
    assert s.simplify(T2.subs(h0,-S/r).doit()-S*(r-s.diff(r,th,2)+2*s.diff(r,th)**2/r)/c0)==0
    print('Moving turning-circle coefficient identities passed.')

def coordinate():
    from functools import lru_cache
    p=s.symbols('p0:3', real=True); R=s.sqrt(sum(x*x for x in p))
    K=R+(p[0]*p[1]+2*p[1]*p[2])/(20*R)+p[0]/10
    h=R+(p[0]*p[2]-p[1]**2)/(7*R)+p[1]/8
    pt=dict(zip(p,[s.Rational(3,4),s.S(1),s.S(0)]));n=3
    H=K*K/2; E=K*h
    @lru_cache(None)
    def d(which,inds):
        return (s.diff([H,E][which],*[p[i] for i in inds]) if inds else [H,E][which]).subs(pt).simplify()
    J=s.Matrix(n,n,lambda i,j:d(0,tuple(sorted((i,j)))))
    g=J.inv();Y=s.Matrix([d(0,(i,)) for i in range(n)])
    Jp=[s.Matrix(n,n,lambda i,j:d(0,tuple(sorted((i,j,k))))) for k in range(n)]
    E0=d(1,());Ep=s.Matrix([d(1,(i,)) for i in range(n)])
    Epp=s.Matrix(n,n,lambda i,j:d(1,tuple(sorted((i,j)))))
    Gt=J[:,0]*E0-Y[0]*Ep
    Gtp=s.Matrix.hstack(*[Jp[i][:,0]*E0+J[:,0]*Ep[i]-J[0,i]*Ep-Y[0]*Epp[:,i] for i in range(n)])
    ric=Gt[0]-Y[0]*s.trace(Gtp*g)/2
    q,th=s.symbols('q th',real=True)
    sub={p[0]:q,p[1]:s.cos(th),p[2]:s.sin(th)}
    k=s.trigsimp(K.subs(sub));v=s.trigsimp(h.subs(sub))
    a=s.diff(k,q);r=s.diff(a,q);b=s.diff(a,th);c=k-q*a+s.diff(k,th,2)
    subs={q:s.Rational(3,4),th:0};ev=lambda z:s.simplify(z.subs(subs))
    av,rv,bv,cv=map(ev,[a,r,b,c])
    hv,hq,hqq,hqt,htt=map(ev,[v,s.diff(v,q),s.diff(v,q,2),s.diff(v,q,th),s.diff(v,th,2)])
    Dv=rv*cv-bv*bv;Dq=ev(s.diff(r,q))*cv+rv*ev(s.diff(c,q))-2*bv*ev(s.diff(b,q))
    T=av*hq-rv*hv-av**2*(cv*hqq-2*bv*hqt+rv*(hv-subs[q]*hq+htt))/(2*Dv)+av*hv*Dq/(2*Dv)
    assert s.simplify(ric/K.subs(pt)**2+T)==0
    print('Exact canonical coordinate curvature agrees at non-reversible anisotropic jet. Ric/L =',float(-T))

if __name__=='__main__':
    factorization()
    turning()
    coordinate()
