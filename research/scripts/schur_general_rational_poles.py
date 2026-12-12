"""Exact moving-pole checks for the general rational obstruction."""
import sympy as S
m,d=S.symbols('m d', positive=True)
J=(m+1)*d+1
assert S.simplify(1+(m+1)/J*(-(m*d+2)/(m*J)-d)+(m+2)/(m*J**2))==0
print('Universal rank-one determinant denominator identity passed.')
x=S.symbols('x1:4'); y=S.symbols('y1:4'); z=S.symbols('z'); Y=S.Matrix(y)
r2=sum(i*i for i in y)
for d in [2,4]:
    for m in [1,2]:
        if d==2:
            q=(1+x[0])*y[0]**2+(1+x[1])*y[1]**2+y[2]**2+x[2]*y[0]*y[2]
        else:
            q=(1+x[0])*y[0]**4+(1+x[1])*y[1]**4+y[2]**4+y[0]**2*y[2]**2+x[2]*y[1]**3*y[2]
        h=r2*q**m+(S.Rational(1,10)+x[1])*y[0]**(m*d+2)+x[2]*y[0]**(m*d+1)*y[2]
        grad=lambda f:S.Matrix([S.diff(f,i) for i in y])
        gx=lambda f:S.Matrix([S.diff(f,i) for i in x])
        n=grad(q); hg=grad(h); a=Y.dot(gx(h)); b=Y.dot(gx(q))
        M=q*S.hessian(h,y)-m*h*S.hessian(q,y)-m*(hg*n.T+n*hg.T)
        # Full canonical equation multiplied by q^(m+2).
        A=q*M+m*(m+1)*h*n*n.T
        rhs=q**2*(grad(a)-2*gx(h))-m*q*(a*n+b*hg+h*(grad(b)-2*gx(q)))+m*(m+1)*h*b*n
        sub={x[0]:0,x[1]:0,x[2]:0,y[0]:1,y[1]:z,y[2]:0}
        qz=q.subs(sub); Az=A.subs(sub).applyfunc(S.expand); rz=rhs.subs(sub).applyfunc(S.expand)
        G=(Az.inv()*rz).applyfunc(S.cancel)
        for gi in G:
            assert S.gcd(S.denom(gi),qz,z)==1,(d,m,gi)
        assert all(S.cancel(i)==0 for i in Az*G-rz)
        assert S.gcd(h.subs(sub),qz,z)==1
        assert S.gcd(S.det(S.hessian(q,y).subs(sub)),qz,z)==1
        n0=n.subs(sub); M0=M.subs(sub); h0=h.subs(sub)
        ell=S.cancel((n0.T*M0.inv()*n0)[0]/qz)
        detfactor=S.cancel(1+m*(m+1)*h0*ell)
        target=-S.Rational(m+2,m*((m+1)*d+1)**2)
        assert S.rem(S.numer(S.cancel(detfactor-target)),qz,z)==0
        print(f'Moving degree-{d} divisor, pole order {m}: full spray has no pole, determinant factor agrees.',flush=True)
