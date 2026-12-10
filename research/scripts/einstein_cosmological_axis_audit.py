import sympy as s
q,k,b,c,d,e=s.symbols('q k b c d e')
p=-1+q+b*q*q+c*q**3+d*q**4+e*q**5
pq=s.diff(p,q); pqq=s.diff(pq,q)
D=p*pq+2*q*p*pqq-q*pq**2
U=1-p*(pq+2*q*pqq)/(2*D); J=p*pq/(2*D)
tr=lambda expr:s.series(expr,q,0,4).removeO().expand()
U=tr(U); J=tr(J); Hp=J+2*q*s.diff(J,q)
R=3*(U**2+4*q*J*s.diff(U,q))+2*q*J*(6*s.diff(J,q)+4*q*s.diff(J,q,2))-Hp**2+4*J*Hp-6*J**2
S=-3*U-Hp-2*J
E=tr(R+k*(S-3*p))
for i in range(4): print(i,s.factor(E.coeff(q,i)))
solb=s.solve(E.coeff(q,1),b)[0]
solc=s.solve(E.coeff(q,2).subs(b,solb),c)[0]
sold=s.solve(E.coeff(q,3).subs({b:solb,c:solc}),d)[0]
print('b,c,d=',solb,s.factor(solc),s.factor(sold))
print('k=.5:',[s.factor(v.subs(k,s.Rational(1,2))) for v in [solb,solc,sold]])
