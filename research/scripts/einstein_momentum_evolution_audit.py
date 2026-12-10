import sympy as s
T,r=s.symbols('T r', real=True)
E=s.Function('E')(T,r)
z=s.diff(E,r); U=s.diff(z,r); V=z/r; f=E-r*z
Dz=lambda h:s.diff(h,r)/U
Dt=lambda h:s.diff(h,T)-s.diff(z,T)*Dz(h)
A=s.diff(f,T)/(2*f)
B=A-s.diff(z,T)/(2*z)
div=2*A-z*Dz(A)+3*B+z*Dz(B)
R=2*Dt(A)-Dt(div)+2*A*div+2*z*(B-A)*Dz(div)-(2*A-z*Dz(A))**2-2*Dz(A)*z*(B-z*Dz(B))-(B+z*Dz(B))**2-2*B**2
lf=s.diff(f,T)/f; lu=s.diff(U,T)/U; lv=s.diff(V,T)/V
Q=s.Rational(3,4)*(lu**2+2*lv**2-3*lf**2)
lam=(s.Rational(3,2)*s.diff(f,T,2)/f-s.diff(U,T,2)/(2*U)-s.diff(V,T,2)/V+Q)/f**2
jets=sorted((R+f**2*lam).atoms(s.Derivative),key=str)
sub={j:s.Symbol('j'+str(i)) for i,j in enumerate(jets)}; sub[E]=s.Symbol('e')
res=s.factor(s.together((R+f**2*lam).xreplace(sub)))
print('Direct coordinate spray Ricci minus momentum identity (signed):',res,flush=True)
assert res==0
scale=s.Function('a')(T); ref=s.sqrt(1+r*r/scale**2)
lref=s.simplify(lam.subs(E,ref).doit())
H=s.diff(scale,T)/scale
expected=3*(s.diff(H,T)+H**2)+2*r*r/scale**2*s.diff(H,T)
assert s.simplify(lref-expected)==0
print('FLRW ratio:',s.simplify(lref),flush=True)

# Finite power-series evolution in x=(r/Rmax)^2; numerical illustration,
# not the analytic Banach-space existence proof or an interval-certified bound.
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import binom
Rmax=.3

def run(eps,N):
    n=N+1; j=np.arange(n); avg=1/(2*j+1)
    def mul(a,b): return np.convolve(a,b)[:n]
    def inv(a):
        c=np.zeros(n); c[0]=1/a[0]
        for k in range(1,n): c[k]=-np.dot(a[1:k+1],c[k-1::-1])/a[0]
        return c
    def integ(a):
        out=np.zeros(n); out[1:]=Rmax**2*a[:-1]/(2*j[:-1]+2); return out
    one=np.zeros(n); one[0]=1
    U0=binom(-1.5,j)*Rmax**(2*j)
    W0=-(2+2*j)*U0
    def rhs(t,state):
        U,W=state.reshape(2,n); V=avg*U; f=one-integ(U)
        iu,iv,iff=inv(U),inv(V),inv(f)
        lu,lv,lf=mul(W,iu),mul(avg*W,iv),-mul(integ(W),iff)
        Q=.75*(mul(lu,lu)+2*mul(lv,lv)-3*mul(lf,lf))
        lam=3*((1-eps*t)**2-eps)
        b=2*Q-2*lam*mul(f,f)
        X=np.zeros(n)
        for k in range(n):
            known=mul(iu,X)+2*mul(iv,avg*X)+3*mul(iff,integ(X))
            X[k]=(b[k]-known[k])/(iu[0]+2*iv[0]*avg[k])
        return np.r_[W,X]
    sol=solve_ivp(rhs,(0,1),np.r_[U0,W0],method='DOP853',rtol=2e-11,atol=2e-13,dense_output=True,max_step=.025)
    assert sol.success
    ts=np.linspace(0,1,101); xs=np.linspace(0,1,101); rs=Rmax*np.sqrt(xs)
    mx=0; minU=1e9; minf=1e9; scale_err=0
    for t,state in zip(ts,sol.sol(ts).T):
        U,W=state.reshape(2,n); A=np.exp(t-eps*t*t/2)
        up=np.polynomial.polynomial.polyval(xs,U); vp=np.polynomial.polynomial.polyval(xs,avg*U); fp=np.polynomial.polynomial.polyval(xs,one-integ(U)); z=rs*vp; Ep=fp+rs*z
        a=-Ep**2+z*z*fp/up+1; b=(rs*Ep-z*fp/up)/A; c=(-rs**2+fp/up)/A**2-1; tang=fp/vp/A**2-1
        norm=np.maximum(np.maximum(np.abs((a+c)/2+np.hypot((a-c)/2,b)),np.abs((a+c)/2-np.hypot((a-c)/2,b))),np.abs(tang))
        mx=max(mx,float(np.max(norm))); minU=min(minU,up.min()); minf=min(minf,fp.min()); scale_err=max(scale_err,abs(U[0]*A*A-1))
    return mx,minU,minf,scale_err
for eps in (0.,.01,.001):
    for N in (10,16): print('eps,N',eps,N,'max normalized g error, min U, min f, axis scale error',run(eps,N),flush=True)
