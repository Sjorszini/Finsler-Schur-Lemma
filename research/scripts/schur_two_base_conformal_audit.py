"""Exact arbitrary-jet conformal curvature coefficients and angular constraints."""
import sympy as s
from functools import lru_cache
p=s.symbols('p0:3');q=s.symbols('q');c,d,e,f=s.symbols('c d e f');n=3
# p0 is translation momentum, p1,p2 in plane; evaluate at (q,1,0), k(q)=1.
P2=p[1]**2+p[2]**2; X=p[0]-q*p[1]
h=P2/2+c*(p[1]*X+X*p[2]**2/(2*p[1])-q*p[2]**2/2-q*p[2]**4/(8*p[1]**2))+d*(X**2-q*X*p[2]**2/p[1]+q**2*p[2]**4/(4*p[1]**2))/2+e*(X**3/p[1]-3*q*X**2*p[2]**2/(2*p[1]**2))+f*X**4/p[1]**2
sub={p[0]:q,p[1]:1,p[2]:0}
@lru_cache(None)
def der(idx):return s.expand((s.diff(h,*[p[i] for i in idx]) if idx else h).subs(sub))
dd=lambda *inds:der(tuple(sorted(inds)))
Y=s.Matrix([dd(i) for i in range(n)])
J=s.Matrix(n,n,lambda i,j:dd(i,j)); g=J.inv().applyfunc(s.factor)
T=[s.Matrix(n,n,lambda i,j:dd(i,j,k)) for k in range(n)]
I=s.Matrix([s.trace(g*T[k]) for k in range(n)]).applyfunc(s.factor)
Ip=[s.Matrix([s.factor(s.trace(g*s.Matrix(n,n,lambda i,j:dd(i,j,k,l))-g*T[l]*g*T[k])) for k in range(n)]) for l in range(n)]
U,V,D,E=s.symbols('U V D E');Z=U+c*V
H1=-U*(D*V+4*U+V*V+3*V*c)/(2*Z**2);H2=-U/Z
G1=V**2*(-D*D-2*D*V-2*D*c+2*E*U-3*V*V-2*V*c+c*c)/(4*Z**2)
G2=-(D*V+2*U+V*c+c*c)/(2*Z)
k3=U*(D-c);k4=U*((D-2*c)*(D-c)+U*(E-1))
sub2={d:c*c+U,e:(3*c*U+k3)/6,f:(3*U*U+4*c*k3+k4)/24}
for a,expected in [(1,(G1,H1)),(2,(G2,H2))]:
    v=s.eye(n)[:,a]
    N=(J*Y.dot(v)+Y*(J*v).T-(J*v)*Y.T-s.Matrix.hstack(*[T[k]*v/2 for k in range(n)]))*g
    trN=n*Y.dot(v)-I.dot(v)/2
    dtrN=n*(J*v)[a]-Y[a]*I[a]-Ip[a][a]/2
    grad=s.factor(2*Y[a]*trN-dtrN-s.trace(N*N))
    hess=s.factor(-Y[a]**2-J[a,a]+Y[a]*I[a]/2)
    for expr,ref in zip((grad,hess),expected):
        assert s.cancel(expr.subs(sub2).subs(q,V/Z)-ref)==0
    print('Direction',a,'arbitrary-jet Hessian and gradient coefficients agree.',flush=True)
alpha,r=s.symbols('alpha r')
op=lambda F:s.diff(F,c)+D*s.diff(F,U)+E*s.diff(F,D)+(1+V*(D+c+V)/U)*s.diff(F,V)
A=alpha*(H1-H2)+G1-G2
B=r*(H1+H2)+G2+alpha*H2
at0=lambda F:s.factor(F.subs(V,0).subs(alpha,1+c*c/(2*U)))
assert s.cancel(at0(op(A))-c*(-3*D*c+8*U+c*c)/(4*U**2))==0
eq=D*U*r+D*U-D*c*c+5*U*c*r+7*U*c+2*c**3
assert s.cancel(at0(op(B)+2*c*B/U)+eq/(2*U**2))==0
eq=eq.subs(D,(8*U+c*c)/(3*c))
assert s.factor(eq.subs(r,0)-(2*U+c*c)*(4*U+5*c*c)/(3*c))==0
assert s.factor(eq.subs(r,-(1+c*c/(2*U))/2)-(2*U+c*c)**2/(3*c))==0
print('Nonreversible turning-point constraints checked.')
