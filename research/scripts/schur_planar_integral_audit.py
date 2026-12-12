"""Exact rational checks for the planar integral-evolution research note."""
import sympy as s
z=s.symbols('z')
d=1-z*z
a,b,c,e=s.symbols('a b c e')
u=a+b*z**2+c*z**4+e*z**6
up=s.diff(u,z); upp=s.diff(u,z,2)
Q=s.expand(s.Rational(3,4)*z*z*d*d*upp**2+z*d*d*u*s.diff(u,z,3)
    +(2*z**4-3*z*z/2-s.Rational(1,2))*u*upp
    +(1+z**4/2)*up**2-(2*z**3+z)*u*up
    +s.Rational(3,2)*(z**3-z)*up*upp+2*u*u)
def fp(poly):
    return sum(co/s.Integer(power-1) for (power,),co in s.Poly(poly,z).terms())
def turn(poly):
    poly=s.Poly(poly,z)
    return poly.nth(2)-poly.nth(0)
assert s.expand(fp(Q)-turn(Q)+s.Rational(2,15015)*(
    105105*a*c-12012*a*e-7865*c*c-22100*c*e-18340*e*e))==0
u=1+s.Rational(147,11)*z**4
H=s.Rational(2646,11)-294*z**4+s.Rational(139944,121)*z**6-s.Rational(124852,121)*z**8
Q=s.expand(Q.subs({a:1,b:0,c:s.Rational(147,11),e:0}))
lam=s.Rational(2624,11)
T=lambda h:z*s.diff(h,z)-z*z*d*s.diff(h,z,2)/2-(1+z*z)*h
assert s.expand(T(H)+Q+lam)==0
assert fp(Q)==turn(Q)==lam
# Independently expand the exact geometric curvature in the base variable.
# Lists contain ordinary Taylor coefficients, not derivatives.
A=[s.S(1),u,H/2,s.S(0)]
P=[s.expand(z*x+d*s.diff(x,z)) for x in A]
B=[s.expand(x-z*s.diff(x,z)+d*s.diff(x,z,2)) for x in A]
M=[s.expand(x-z*s.diff(x,z)) for x in A]
At=[A[1],2*A[2],3*A[3]]
def mul(x,y,n):
    return [s.cancel(sum(x[i]*y[j-i] for i in range(j+1)
                if i<len(x) and j-i<len(y))) for j in range(n+1)]
def div(x,y,n):
    out=[]
    for j in range(n+1):
        out.append(s.cancel((x[j]-sum(y[i]*out[j-i]
                        for i in range(1,j+1)))/y[0]))
    return out
def wlog(f):
    x=div([f[1],2*f[2],3*f[3]],f,2)
    y=div([s.diff(i,z) for i in f],f,2)
    return [s.cancel(i-d*j) for i,j in zip(mul(P,x,2),mul(At,y,2))]
la,lb,lm,lp=map(wlog,[A,B,M,P])
L1=[s.cancel(lp[i]-(la[i]+lb[i])/2-z*At[i]) for i in range(3)]
L2=[s.cancel((la[i]-lm[i])/2-z*At[i]) for i in range(3)]
R=[]
for j in range(2):
    val=0
    for l in [L1,L2]:
        val+=mul(P,[l[1],2*l[2]],1)[j]-d*mul(At,[s.diff(x,z) for x in l],1)[j]+mul(l,l,1)[j]
    R.append(s.cancel(val))
assert R[0]==-lam
assert turn(R[1])==s.Rational(6448302,121)
assert fp(R[1])==s.Rational(-9364497408,951665)
assert turn(R[1])!=fp(R[1])
print('All exact planar slice and third-order checks passed.')
print('lambda=',lam,'lambda prime (turn)=',turn(R[1]),
      'lambda prime (axis)=',fp(R[1]))
