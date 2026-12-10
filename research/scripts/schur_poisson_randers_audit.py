"""Executed exact symbolic audit of the unified critical Randers Poisson construction."""
import sympy as S
F,r,b,q=S.symbols('F r b q', nonzero=True)
N=S.Matrix([[-b*F/(2*r),-b*b/(2*r)-F*q/2],[F*F/(2*r),F*b/(2*r)]])
assert S.simplify(S.trace(N))==0
assert S.simplify(S.trace(N*N)+F**3*q/(2*r))==0
print('rank-two cancellation verified')
for n,sign in [(3,1),(3,-1),(4,1),(5,1)]:
    x=S.symbols('x:'+str(n),real=True);y=S.Matrix(S.symbols('y:'+str(n),real=True))
    H=S.diag(sign,*([1]*(n-2)));w=y[1:,:];a=y[0];v=x[1];phi=1+v+v*v
    dphi=S.Matrix([S.diff(phi,z) for z in x[1:]]);W=H.inv()*dphi;b=dphi.dot(w)
    q=(w.T*H*w)[0];r=S.sqrt(a*a+phi*q);F=(r+a)/phi;L=F*F
    G=S.Matrix([-F*b/2,*list(F*F*W/4)])
    p={z:0 for z in x}; p.update({y[0]:S.Integer(2),y[1]:S.Integer(1)})
    p.update({z:S.Integer(0) for z in y[2:]})
    g=S.hessian(L,list(y))/2
    rhs=S.Matrix([sum(y[j]*S.diff(L,x[j],y[i]) for j in range(n))-S.diff(L,x[i]) for i in range(n)])/4
    assert all(S.simplify(t.subs(p))==0 for t in g*G-rhs)
    N=G.jacobian(y);J=S.simplify(S.trace(N));assert J==0
    ric=2*sum(S.diff(G[i],x[i]) for i in range(n))-S.trace(N*N)
    target=(S.trace(H.inv()*S.hessian(phi,list(x[1:])))/2)*L
    assert S.simplify((ric-target).subs(p))==0
    print('direct full-coordinate test n=',n,'spatial sign=',sign,'passed, Ric=',S.simplify(ric.subs(p)))
# Direct harmonic/nonharmonic checks for the original manuscript's ansatz.
t,v,x=S.symbols('t v x'); y=S.Matrix(S.symbols('a b c',real=True)); pcoords=[t,v,x]
r=S.sqrt(y.dot(y)); P=r+y[0]; E=S.Matrix([1,0,0])
for u in [v*v-x*x+v*x,v*v+x*x]:
    W=S.Matrix([0,S.diff(u,v),S.diff(u,x)]); B=W.dot(y); G=B*y+r*B*E-r*P*W
    p={v:S.Rational(1,3),x:S.Rational(1,4),y[0]:2,y[1]:2,y[2]:1}
    g0=S.hessian(P**2,list(y))/2
    rhs=B*S.Matrix([S.diff(P**2,z) for z in y])-P**2*W
    assert all(S.simplify(c.subs(p))==0 for c in g0*G-rhs)
    N=G.jacobian(y);J=S.trace(N)
    R=2*sum(S.diff(G[i],pcoords[i]) for i in range(3))-sum(y[i]*S.diff(J,pcoords[i]) for i in range(3))+2*sum(G[i]*S.diff(J,y[i]) for i in range(3))-S.trace(N*N)
    target=2*W.dot(W)*P**2-2*r*P*(S.diff(u,v,2)+S.diff(u,x,2))
    assert S.simplify((R-target).subs(p))==0
    print('3D conformal point test:',u,'Ric',S.simplify(R.subs(p)))
