import sympy as S
u,z=S.symbols('u z');w=u-z*z;n=S.symbols('n')
def spray(f):
 p=S.diff(f,z)/f;q=S.diff(f,u)/f
 D=1-z*p/2+w*(2*S.diff(p,z)+p*p)/4
 B=S.cancel((S.diff(p,z)+p*p/2+2*z*S.diff(p,u)+z*p*q-2*q)/(4*D))
 A=S.cancel((p+2*z*q)/4-w*p*B/2)
 return A,B
def ric(A,B,n):
 J=(n+1)*A-(n-1)*z*B+w*S.diff(B,z)
 return 2*(S.diff(A,z)+2*z*S.diff(A,u)+2*w*S.diff(B,u)+(n-1)*B)-S.diff(J,z)-2*z*S.diff(J,u)+2*(A*J+w*B*S.diff(J,z))-4*A*A-4*w*B*(S.diff(A,z)-B)-(A-z*B+w*S.diff(B,z))**2-(n-2)*(A-z*B)**2
t,k,d,h,j,hz,hu=S.symbols('t k d h j hz hu', nonzero=True)
p=k/t+h;q=-k*d/t+j
D=1-z*p/2+w*(2*(-k/t**2+hz)+p*p)/4
B=(-k/t**2+hz+p*p/2+2*z*(k*d/t**2+hu)+z*p*q-2*q)/(4*D)
A=(p+2*z*q)/4-w*p*B/2
assert S.factor(S.limit(t**2*D,t,0)-w*k*(k-2)/4)==0
assert S.factor(S.limit(B,t,0)-(1-2*z*d)/(2*w))==0
assert S.factor(S.limit(t*A,t,0))==0
res=S.symbols('b_res')
assert S.expand(2*w*w*k*(k+1)*res**2-w*w*k*k*res**2-w*w*k*(k+2)*res**2)==0
a,b,c,ap,bp,cp,H=S.symbols('a b c ap bp cp H')
for f,fu in [(a+b*z,ap+bp*z),(a+b*z+c*z*z,ap+bp*z+cp*z*z)]:
 fz=S.diff(f,z);D=S.expand(f*f-z*f*fz/2+w*(2*f*S.diff(fz,z)-fz*fz)/4)
 num=S.expand(f*(S.diff(fz,z)+2*z*S.diff(fu,z)-2*fu)-fz*(fz+2*z*fu)/2)
 print('polynomial coefficient equations',S.Poly(num-4*H*D,z).all_coeffs())
 print(S.solve(S.Poly(num-4*H*D,z).all_coeffs(),[ap,bp,cp,H],dict=True))
for f in [1/u+z/u**S.Rational(3,2),1/u+z/u**S.Rational(3,2)+2*z*z/u**2]:
 A,B=spray(f);assert S.simplify(A+z/(2*u))==0;assert S.simplify(B-1/(2*u))==0
assert S.factor(ric(-z/(2*u),1/(2*u),n)-(n-2)*w/u**2)==0
print('moving poles and forced cylinder spray checked')
f=1+u/5+z/7+u*z/13+z*z/11
A,B=spray(f);R=ric(A,B,3)
x=S.Matrix(S.symbols('x:3',real=True)); y=S.Matrix(S.symbols('y:3',real=True)); rr=S.sqrt(y.dot(y));uu=x.dot(x);zz=x.dot(y)/rr; X=x-zz*y/rr
L=rr**2*f.subs({u:uu,z:zz},simultaneous=True)
G=rr**2*(A.subs({u:uu,z:zz},simultaneous=True)*y/rr+B.subs({u:uu,z:zz},simultaneous=True)*X)
pt=dict(zip([*x,*y],[S.Rational(1,3),S.Rational(1,4),S.Rational(1,5),2,2,1])); gp=G.subs(pt); g=S.hessian(L,list(y)).subs(pt)/2
rhs=S.Matrix([sum(y[j]*S.diff(L,x[j],y[i]) for j in range(3))-S.diff(L,x[i]) for i in range(3)]).subs(pt)/4
assert all(S.simplify(v)==0 for v in g*gp-rhs)
N=G.jacobian(y); J=S.trace(N)
val=2*sum(S.diff(G[i],x[i]).subs(pt) for i in range(3))-sum(y[i].subs(pt)*S.diff(J,x[i]).subs(pt) for i in range(3))+2*sum(gp[i]*S.diff(J,y[i]).subs(pt) for i in range(3))-S.trace(N.subs(pt)**2)
target=rr.subs(pt)**2*R.subs({u:uu.subs(pt),z:zz.subs(pt)},simultaneous=True)
assert S.simplify(val-target)==0
print('nonreversible coordinate check Ric=',S.N(val,12))
