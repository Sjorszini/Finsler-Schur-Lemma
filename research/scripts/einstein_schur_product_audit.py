import sympy as s
n,eps,a,d,al,F=s.symbols('n eps a d alpha F', real=True)
M=s.Matrix([[d,0,eps],[al,a/al,d/al],[a,1,0]])
C=s.Matrix([[1,0,0],[al,d,0],[0,-(2*al+a),-al]])
T=C*M
tr=s.factor(n*d+s.trace(T)); tr2=s.expand(n*d*d+2*d*s.trace(T)+s.trace(T*T))
assert s.simplify(tr-(n-1)*d)==0
assert s.simplify(tr2-((n+1)*d*d-2*eps*(3*al+a)*(al+a)))==0
R=s.expand(2*(n-1)*(d*d-eps*al*(al+a))-tr2)
r2=s.symbols('r2')
assert s.factor((R-(eps*(5-n)*(al+a)**2-(n-3)*r2)).subs(r2,eps*(al**2-a*a)-d*d)).subs(eps**2,1)==0
print('general trace and Ricci checked')
for e in [-1,1]:
 a,d,w=s.symbols('a d w',real=True); ys=[a,d,w]; y=s.Matrix(ys)
 q=a*a+e*(d*d+w*w); al=s.symbols('al',positive=True); F=al+a
 def dy(f,i):return s.diff(f,ys[i])+s.diff(f,al)*s.diff(q,ys[i])/(2*al)
 def red(f):
  num,den=s.fraction(s.cancel(f));return s.factor(s.Poly(num,al).rem(s.Poly(al**2-q,al)).as_expr()/den)
 L=e*F**2; G=d*y+al*d*s.Matrix([1,0,0])-al*F*s.Matrix([0,e,0]); g=s.Matrix(3,3,lambda i,j:dy(dy(L,i),j)/2)
 for i,f in enumerate(g*G-2*d*g*y+L*s.Matrix([0,1,0])):assert red(f)==0,(i,f)
 N=s.Matrix(3,3,lambda i,j:dy(G[i],j));div=s.trace(N)
 Ric=2*sum(G[i]*dy(div,i) for i in range(3))-s.trace(N*N)
 assert red(Ric-2*L)==0
 print('direct 3D check',e,'passed')
