"""Executed exact symbolic checks of the angular pole and infinity argument."""
import sympy as S
s,u,k,p,dp,h,j,hs,hu=S.symbols('s u k p dp h j hs hu', nonzero=True)
t=S.symbols('t');w=u-s
P=k/t+h; D=-k*dp/t+j
P_s=-k/t**2+hs;P_u=k*dp/t**2+hu
Den=1+(w-s)*P+w*s*(2*P_s+P**2)
Num=2*(P-D)+4*s*(P_s+P_u)+2*s*P*(P+D)
B=Num/(4*Den); A=(P+D)/2-w*P*B
assert S.factor(S.limit(t**2*Den,t,0)-w*s*k*(k-2))==0
assert S.factor(S.limit(B,t,0)-(1-dp)/(2*w))==0
assert S.factor(S.limit(t*A,t,0))==0
print('Generic angular pole: determinant leading term, finite B, and cancellation of a pole verified.')
v=S.symbols('v');q0,q1,q2,q3=S.symbols('q0 q1 q2 q3')
P=k*v+q1*v**2; D=q0+q2*v
P_s=-k*v**2-2*q1*v**3;P_u=q3*v**2
Den=1+(u-2/v)*P+(u-1/v)/v*(2*P_s+P**2)
Num=2*(P-D)+4/v*(P_s+P_u)+2/v*P*(P+D)
assert S.simplify(S.limit(Den,v,0)-(1-k*k))==0
assert S.simplify(S.limit(Num,v,0)-2*(k-1)*q0)==0
print('Angular infinity: nonzero determinant limit for polynomial degrees >=2 verified.')
f=(1+u+s)/(1+(s-u/3)**2)
P=S.diff(f,s)/f;D=S.diff(f,u)/f
DD=1+(u-2*s)*P+(u-s)*s*(2*S.diff(P,s)+P**2)
BB=S.cancel((2*(P-D)+4*s*(S.diff(P,s)+S.diff(P,u))+2*s*P*(P+D))/(4*DD))
AA=S.cancel((P+D)/2-(u-s)*P*BB)
for v0 in [S.I,-S.I]:
 assert S.simplify(S.denom(BB).subs({s:u/3+v0}))!=0
 assert S.simplify(S.denom(AA).subs({s:u/3+v0}))!=0
print('Exact two-complex-pole example: both spray coefficients are regular at both poles.')
# Exact constant curvature checks.
n=S.symbols('n')
dw=lambda f:S.diff(f,u)
ds=lambda f:S.diff(f,u)+S.diff(f,s)
def R(f):
 p=S.cancel(S.diff(f,s)/f);q=S.cancel(S.diff(f,u)/f)
 D=S.cancel(1+(w-s)*p+w*s*(2*S.diff(p,s)+p*p))
 B=S.cancel((2*(p-q)+4*s*(S.diff(p,s)+S.diff(p,u))+2*s*p*(p+q))/(4*D))
 a=S.cancel((p+q)/2-w*p*B)
 J=S.cancel((n+1)*a-(n-1)*B+2*w*S.diff(B,s))
 out=2*(a+2*s*ds(a)+2*w*dw(B)+(n-1)*B)-J-2*s*ds(J)+2*(s*a*J+w*B*(J+2*s*S.diff(J,s)))-4*s*a*a-4*w*B*(a+2*s*(ds(a)-dw(a))-B)-s*(a-B+2*w*S.diff(B,s))**2-(n-2)*s*(a-B)**2
 return S.factor(out)
for f,K in [(1+s/(1-u),1),((1+u)**-2,4)]:
 assert S.cancel(R(f)-(n-1)*K*f)==0
 print('constant curvature check:',f,'lambda=',(n-1)*K)
