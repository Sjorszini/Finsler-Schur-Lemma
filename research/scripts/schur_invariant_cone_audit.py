import sympy as S
F,r,b,c,v,p,p1,p2=S.symbols('F r b c v p p1 p2',real=True, nonzero=True)
a0=S.symbols('a0')
G=S.Matrix([b*c/2-F*b*(p1+v)/2,-F*c/2+F**2*p1/4,F*b/2])
A=G.jacobian([a0,b,c]); B=G.diff(F)
m=S.Matrix([[F,b,F*v+c]])/r
assert S.simplify((m*B)[0])==0
assert S.trace(A)==0
assert S.simplify(S.trace(A*A)+F**2/2)==0
Fx=S.Matrix([[0,(2*c*F-p1*F**2)/(2*r),0]])
assert S.simplify(Fx-m*A)==S.zeros(1,3)
N=A+B*m
R=F**2*p2/2+2*(Fx*B)[0]-S.trace(N*N)
assert S.simplify(R-F**2*(1+p2)/2)==0
print('Exact direct symbolic Ricci identity and horizontal chain-rule cancellation verified.')
from fractions import Fraction as Q
k=Q(7,5); pmin=Q(3,2);pmax=Q(5,2)
lo=pmin/k-1;hi=pmax/k-1
assert lo==Q(1,14) and hi==Q(11,14)
assert Q(9)/(9+pmax)>hi**2
print('Cone bounds and a=3|w| admissibility checked exactly.')
