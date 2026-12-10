import sympy as S
z,n,f,fp,fpp,c,cp,cpp=S.symbols('z n f fp fpp c cp cpp', real=True)
def dt(e): return S.diff(e,f)*fp+S.diff(e,fp)*fpp+S.diff(e,c)*cp+S.diff(e,cp)*cpp
def ric(p):
    p1=S.diff(p,z); p2=S.diff(p,z,2)
    W=2*p*p2-p1*p1
    pt=dt(p); ptz=S.diff(pt,z)
    U=S.factor((p2*(pt-z*ptz)-(p1-z*p2)*ptz)/(2*W))
    Q=S.factor((-(p1-z*p2)*(pt-z*ptz)+(2*p-2*z*p1+z*z*p2)*ptz)/(2*W))
    H=S.factor(Q-z*U)
    D=S.factor((n+1)*U+S.diff(H,z)+(n-2)*H/z)
    return 2*dt(U)-dt(D)+2*(U*D+H*S.diff(D,z))-(2*U-z*S.diff(U,z))**2-2*S.diff(U,z)*(2*Q-z*S.diff(Q,z))-S.diff(Q,z)**2-(n-2)*(Q/z)**2
# At a=1; z=|w|/a. The radial block inversion gives exact canonical spray.
# Ric expression includes all nonlinear terms, not a perturbation in f.
for name,P in [('flat quadratic',z*z-1),('nonquadratic Minkowski',(z**4-1)/2)]:
    R=ric(P+f*P**2)
    assert S.simplify(R.subs(z,1))==0
    assert S.simplify(S.diff(R,z).subs(z,1)/S.diff(P,z).subs(z,1)-(4-n)*fpp)==0
    print(name,'exact first null coefficient checked',flush=True)
P=(z**4-1)/2
r=ric(c*P+f*c*c*P**2)-ric(c*P)
assert S.simplify(r.subs(z,1))==0
coef=S.factor(S.diff(r,z).subs(z,1)/(c*S.diff(P,z).subs(z,1)))
assert S.simplify(coef-(4-n)*(fpp+3*fp*cp/c+2*f*cpp/c))==0
print('base-dependent nonquadratic reference exact first null coefficient:',coef,flush=True)
