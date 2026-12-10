import sympy as S
# Coordinates (t,x,z,u); theta = A(x) dz, phi=phi(x), gamma=diag(eps,1).
t,x,z,u=S.symbols('t x z u'); coords=[t,x,z,u]; A=S.Function('A')(x); p=S.Function('p')(x)
for eps in [1,-1]:
 h=S.Matrix([[0,0,0,1],[0,eps,0,0],[0,0,1,A],[1,0,A,-p]])
 hi=h.inv(); n=4
 C=[[[S.simplify(sum(hi[i,k]*(S.diff(h[k,j],coords[l])+S.diff(h[k,l],coords[j])-S.diff(h[j,l],coords[k])) for k in range(n))/2) for l in range(n)] for j in range(n)] for i in range(n)]
 Ric=S.Matrix(n,n,lambda j,l:S.simplify(sum(S.diff(C[i][j][l],coords[i])-S.diff(C[i][j][i],coords[l])+sum(C[i][i][k]*C[k][j][l]-C[i][l][k]*C[k][j][i] for k in range(n)) for i in range(n))))
 expected=S.zeros(n);expected[2,3]=expected[3,2]=-eps*S.diff(A,x,2)/2;expected[3,3]=eps*(S.diff(p,x,2)+S.diff(A,x)**2)/2
 assert Ric==expected,(Ric,expected)
 print('ambient signature',eps,'Ricci',Ric)
 a,b,c=S.symbols('a b c'); y=S.Matrix([a,b,c]); xx=coords[:3]; aa=x+x*x; pp=1+x+x*x
 rr=S.sqrt((a+aa*c)**2+pp*(eps*b*b+c*c));F=(rr+a+aa*c)/pp; L=F**2
 Gbar=S.Matrix([sum(C[i][j][k]*[a,b,c,F][j]*[a,b,c,F][k]/2 for j in range(n) for k in range(n)) for i in range(3)]).subs({A:aa,p:pp}).doit()
 J=S.simplify(S.trace(Gbar.jacobian(y))); assert J==0
 N=Gbar.jacobian(y); pt={x:0,a:3,b:1,c:1}
 R=2*sum(S.diff(Gbar[i],xx[i]) for i in range(3))-S.trace(N*N)
 target=eps*(-2*c*F+S.Rational(3,2)*F**2)
 assert S.simplify((R-target).subs(pt))==0
 rhs=S.Matrix([sum(y[j]*S.diff(L,xx[j],y[i]) for j in range(3))-S.diff(L,xx[i]) for i in range(3)])/4
 assert all(S.simplify(v.subs(pt))==0 for v in S.hessian(L,list(y))*Gbar/2-rhs)
 print('Finsler exact check',eps, S.simplify(R.subs(pt)))
