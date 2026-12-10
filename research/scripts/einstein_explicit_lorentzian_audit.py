import sympy as S
a,b=S.symbols('a b',positive=True); c,d,e=S.symbols('c d e',real=True)
y=S.Matrix([a,b,c,d,e]); r2=b*b+c*c+d*d+e*e; A=a*a-2*r2; F=(S.sqrt(A)+a)/2; L=-F**2
G=S.Matrix([a*F-A/2,b*F,c*F,d*F,e*F]); at={c:0,d:0,e:0}
g=S.hessian(L,list(y))/2
err=(g*(a*y-G)-L*S.Matrix([1,0,0,0,0])/2).subs(at)
assert all(S.simplify(x)==0 for x in err)
N=G.jacobian(list(y)); div=S.trace(N)
ric=2*sum(G[i]*S.diff(div,y[i]) for i in range(5))-S.trace(N*N)
lin=2*G[0]-a*div
assert S.simplify(ric.subs(at))==0
assert S.simplify((lin-4*L).subs(at))==0
assert g.subs({b:0,c:0,d:0,e:0})==S.diag(-1,1,1,1,1)
print('direct canonical spray, Ricci terms, and axial signature verified')
