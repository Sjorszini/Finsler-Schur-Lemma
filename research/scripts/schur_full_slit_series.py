"""Finite Taylor audit for the analytic full-slit spherical Einstein construction."""
import sympy as s
w,v=s.symbols('w v') # v = s = (x dot y)^2/|y|^2
n=3
j=lambda a,B:(n+1)*a-(n-1)*B+2*w*(s.diff(B,v)-s.diff(B,w))
def lin_spray(a,B):
 J=j(a,B)
 return s.expand(2*(a+2*v*s.diff(a,v)+2*w*s.diff(B,w)+(n-1)*B)-J-2*v*s.diff(J,v))
def nonlin_spray(a,B):
 J=j(a,B)
 return s.expand(2*(v*a*J+w*B*(J+2*v*(s.diff(J,v)-s.diff(J,w))))-4*v*a*a-4*w*B*(a+2*v*(s.diff(a,v)-s.diff(a,w))-B)-v*(a-B+2*w*(s.diff(B,v)-s.diff(B,w)))**2-(n-2)*v*(a-B)**2)
def lin(h):
 a=s.diff(h,v)/2; B=s.diff(h,v)/2-s.diff(h,w)+v*(s.diff(h,v,2)-s.diff(h,v,w))
 return lin_spray(a,B)
def solve(rhs,m):
 rhs=s.expand(rhs); out=0;kap=s.Rational(n-1,2)
 for i in range(m):
  l=m-i-1; mon=w**(i+1)*v**l; A=-(i+1)*(i+kap)*(2*l+2)*(2*l+3)
  b=s.expand(rhs-lin(out)).coeff(w,i).coeff(v,l)/A
  out+=b*mon
 assert s.expand(lin(out)-rhs)==0
 return s.expand(out)
h=solve(w+v,2)
ell=s.diff(h,v)-s.diff(h,w);T1=h+(w-v)*ell+2*w*v*(s.diff(ell,v)-s.diff(ell,w))
a1=s.diff(h,v)/2; B1=s.diff(h,v)/2-s.diff(h,w)+v*(s.diff(h,v,2)-s.diff(h,v,w))
a2=-h*s.diff(h,v)/2-w*ell*B1;B2=-T1*B1-v*ell*s.diff(h,v)/2
R2=lin_spray(a2,B2)+nonlin_spray(a1,B1)
h4=solve((w+v)*h-R2,4)
print('h2:',h)
print('quadratic Ricci term:',s.factor(R2))
print('h4:',h4)
res=s.expand(lin(h4)+R2-(w+v)*h)
assert res==0
print('residual through eps^2:',res)
