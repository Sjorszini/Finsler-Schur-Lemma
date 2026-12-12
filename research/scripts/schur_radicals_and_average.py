"""Independent low-order and pole checks. All computations use exact algebra."""
import sympy as S
t,z=S.symbols("t z")
A,D=[S.Function(k)(t,z) for k in ("A","D")]
B=A-D/2
J=2*A-z*A.diff(z)+2*B+z*B.diff(z)
W=lambda h:h.diff(t)+z*D*h.diff(z)
direct=(2*A.diff(t)-J.diff(t)+2*A*J-z*D*J.diff(z)
        -(2*A-z*A.diff(z))**2-2*A.diff(z)*z*(B-z*B.diff(z))
        -(B+z*B.diff(z))**2-B**2)
reduced=(2*(A*A-W(A))+W(D+z*D.diff(z)/2)
         -D**2/2-z*D*D.diff(z)/2-z**2*D.diff(z)**2/4)
assert S.expand(direct-reduced)==0
a,b=[S.Function(k)(t) for k in ('a','b')]
r=S.sqrt(a+b*z*z)
d=a.diff(t)/(2*a)-b.diff(t)/b-b.diff(t)*z*z/(2*a)
assert S.simplify(r.diff(z,2)-a*b/r**3)==0
assert S.simplify(r.diff(z,t)+z*d*r.diff(z,2))==0
assert S.simplify((r.diff(t)+z*d*r.diff(z))/(2*r)-(a.diff(t)-b.diff(t)*z*z)/(4*a))==0
k=S.symbols('k')
assert S.expand(k*(k+1)/2-k*k/4-k*(k+2)/4)==0
eta,K=S.symbols('eta K')
h=S.Function('h')(t)
f=1+z*z/2+eta*z**4
D0=-h*f.diff(z)/(z*f.diff(z,2))
A0=(h+z*D0*f.diff(z)/f)/2
trunc=lambda v:v.series(z,0,3).removeO()
res=trunc(reduced.subs({A:trunc(A0),D:trunc(D0)}).doit()+K*z*z+2*h.diff(t)*f**2)
print('Fixed shape residual:',S.factor(res))
assert S.simplify(res-z*z*(K+(3+16*eta)*(h.diff(t)-h*h)))==0
print('Radial trace and both radical identities passed')

x=S.symbols('x:3')
y=S.symbols('y:3')
u=sum(i*i for i in x)
v=sum(i*i for i in y)
p=sum(i*j for i,j in zip(x,y))
h4=-S.Rational(29,480)*u*u*v+S.Rational(17,240)*u*p*p-p**4/(96*v)
flow=lambda g:sum(i*g.diff(j) for i,j in zip(y,x))
volume=sum(h4.diff(i,2) for i in y)/4
P=[S.cancel(flow(volume.diff(i))) for i in y]
for i in range(3):
    assert S.cancel(P[i]-(5*p**2/v-u)*(x[i]-p*y[i]/v)/16)==0
scalar=sum(P[i].diff(x[i])+flow(P[i]).diff(y[i]) for i in range(3))
assert S.cancel(scalar-(u-3*p**2/v)/4)==0
assert S.cancel(flow(scalar)+p)==0
print('Mean Landsberg leading term, scalar and its flow derivative passed')
