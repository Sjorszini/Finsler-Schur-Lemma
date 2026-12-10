import sympy as S
z=S.symbols('z',positive=True); n=S.symbols('n',integer=True,positive=True)
p=S.Function('p')(z); p1=S.diff(p,z); p2=S.diff(p,z,2); W=2*p*p2-p1*p1
U=1-p*p2/W; H=p*p1/W; Q=z*U+H
D=(n+1)*U+S.diff(H,z)+(n-2)*H/z
Ric=2*(U*D+H*S.diff(D,z))-(2*U-z*S.diff(U,z))**2-2*S.diff(U,z)*(2*Q-z*S.diff(Q,z))-S.diff(Q,z)**2-(n-2)*(Q/z)**2
R=(n-1)*(U**2+2*H*S.diff(U,z))+2*H*S.diff(H,z,2)-S.diff(H,z)**2+2*(n-2)*H*S.diff(H,z)/z-3*(n-2)*H**2/z**2
assert S.simplify(Ric-R)==0
assert S.simplify(S.diff(R,S.diff(p,z,4))+4*p**3*p1**2/W**3)==0
print('general dimension compact Ricci and fourth-order coefficient checked',flush=True)
j=S.symbols('j0:7'); m={S.diff(p,z,k):j[k] for k in range(7)}
for name,z0,p0,d0,e0,answer in [('positive',S.Integer(1),S.Integer(2),S.Integer(2),S.Integer(2),-2),('Lorentzian',S.Rational(1,2),-S.Rational(3,4),S.Integer(1),S.Integer(2),S.Rational(1280,27))]:
 vals={z:z0,n:4,j[0]:p0,j[1]:d0,j[2]:e0,j[3]:0}
 val=S.factor((R-p).xreplace(m).subs(vals,simultaneous=True));sol=S.solve(val,j[4])[0]
 assert sol==answer
 print(name,'p4=',sol,'det radial=',(2*p0*e0-d0*d0)/4,flush=True)
vals={z:1,n:4,j[0]:2,j[1]:2,j[2]:2,j[3]:0,j[4]:-2}
for order,answer in [(5,13),(6,-54)]:
 val=S.factor(S.diff(R-p,z,order-4).xreplace(m).subs(vals,simultaneous=True));sol=S.solve(val,j[order])[0];assert sol==answer;vals[j[order]]=sol
 print('positive profile derivative',order,sol,flush=True)
# Independent direct coordinate check of spray via vertical Hessian and curvature in n=4.
a,b,c,d=S.symbols('a b c d',real=True); ys=[a,b,c,d]; r=S.sqrt(b*b+c*c+d*d); zz=r/a
L0=a*a*S.Function('p')(zz); ap,bp=S.symbols('ap bp',positive=True)
M=(S.hessian(L0,ys)/2).subs({c:0,d:0}).subs({a:ap,b:bp}).applyfunc(S.simplify)
M=M.applyfunc(lambda e:e.replace(lambda q:isinstance(q,S.Subs) and isinstance(q.expr,S.Derivative),lambda q:j[len(q.expr.variables)]).subs(S.Function('p')(bp/ap),j[0]))
Gdirect=(ap*S.Matrix([ap,bp,0,0])-ap**2*j[0]*M.inv()*S.Matrix([1,0,0,0])/2).applyfunc(S.factor)
Wj=2*j[0]*j[2]-j[1]**2
assert S.simplify(Gdirect[0]-ap**2*(1-j[0]*j[2]/Wj))==0
assert S.simplify(Gdirect[1]-ap**2*(bp/ap*(1-j[0]*j[2]/Wj)+j[0]*j[1]/Wj))==0
assert M[2,2]==M[3,3] and S.simplify(M[2,2]-ap*j[1]/(2*bp))==0
print('direct canonical spray and transverse Hessian checked',flush=True)
Uf=S.Function('U'); Qf=S.Function('Q'); G=S.Matrix([a*a*Uf(zz),a*a*Qf(zz)*b/r,a*a*Qf(zz)*c/r,a*a*Qf(zz)*d/r]); N=G.jacobian(ys); div=S.trace(N)
rr=2*sum(G[i]*S.diff(div,ys[i]) for i in range(4))-S.trace(N*N)
rr=S.simplify(rr.subs({c:0,d:0,a:1,b:z}))
u=Uf(z); q=Qf(z); h=q-z*u; DD=2*u-z*S.diff(u,z)+S.diff(q,z)+2*q/z
expected=2*(u*DD+h*S.diff(DD,z))-(2*u-z*S.diff(u,z))**2-2*S.diff(u,z)*(2*q-z*S.diff(q,z))-S.diff(q,z)**2-2*(q/z)**2
assert S.simplify(rr-expected)==0
print('direct 4D Ricci trace checked',flush=True)
