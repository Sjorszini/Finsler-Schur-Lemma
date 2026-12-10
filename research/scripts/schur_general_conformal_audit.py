import sympy as S
n,r,a,b,c,h=S.symbols('n r a b c h',real=True);P=r+a
Y=S.Matrix([1,0,0]);E=S.Matrix([0,1,0]);W=S.Matrix([0,0,1]);du=S.Matrix([[b,c,h]]);ell=S.Matrix([[r,a/r,b/r]]);dt=S.Matrix([[a,1,c]])
H=Y*(du+c*ell)+E*(b*ell+r*du)-W*((2*r+a)*ell+r*dt)
N0=b+r*c
trN=n*N0+S.trace(H);trN2=n*N0**2+2*N0*S.trace(H)+S.trace(H*H)
assert S.expand(trN-(n-1)*b-(n+1)*r*c)==0
D=N0*Y+r*b*E-r*P*W
R=S.factor(2*(((n-1)*du+(n+1)*c*ell)*D)[0]-trN2)
assert S.expand(R-2*P*(P*h-2*c*b)-(n-3)*((b+r*c)**2-2*h*r*P))==0
# Full-coordinate point checks without restricting the base gradient or Hessian.
t,v,x=S.symbols('t v x'); y=S.Matrix(S.symbols('a b c',real=True)); coords=[t,v,x]; E=S.Matrix([1,0,0]); r=S.sqrt(y.dot(y)); P=r+y[0]; g0=S.hessian(P**2,list(y))/2
for u in [t*v+t*x+v*x+t*t+2*v*v-x*x, -S.log(t)/2]:
 W=S.Matrix([S.diff(u,z) for z in coords]); c=W[0];b=W.dot(y); G=(b+r*c)*y+r*b*E-r*P*W
 pt={t:S.Rational(2),v:S.Rational(1,3),x:S.Rational(1,4),y[0]:2,y[1]:2,y[2]:1}
 rhs=b*S.Matrix([S.diff(P**2,z) for z in y])-P**2*W
 assert all(S.simplify(c.subs(pt))==0 for c in g0*G-rhs)
 N=G.jacobian(y);J=S.trace(N)
 R=2*sum(S.diff(G[i],coords[i]) for i in range(3))-sum(y[i]*S.diff(J,coords[i]) for i in range(3))+2*sum(G[i]*S.diff(J,y[i]) for i in range(3))-S.trace(N*N)
 target=2*P*(P*W.dot(W)-2*c*b-r*sum(S.diff(u,z,2) for z in coords))
 assert S.simplify((R-target).subs(pt))==0
 print('direct full-coordinate test passed:',u, 'Ric=',S.simplify(R.subs(pt)))
 if u==-S.log(t)/2:
  assert S.simplify((R+S.Rational(1,2)*S.exp(4*u)*P**2).subs(pt))==0
