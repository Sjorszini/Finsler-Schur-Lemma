"""Independent coefficientwise audit and rational quantitative constants."""
import sympy as S
from math import comb, factorial
from fractions import Fraction as F
w,s=S.symbols('w s')
n=S.symbols('n',integer=True,positive=True)
def lin(h):
 a=S.diff(h,s)/2
 B=S.diff(h,s)/2-S.diff(h,w)+s*(S.diff(h,s,2)-S.diff(h,s,w))
 J=(n+1)*a-(n-1)*B+2*w*(S.diff(B,s)-S.diff(B,w))
 return S.expand(2*(a+2*s*S.diff(a,s)+2*w*S.diff(B,w)+(n-1)*B)-J-2*s*S.diff(J,s))
j,l=S.symbols('j l',integer=True,positive=True);kap=(n-1)/2
A=-j*(j-1+kap)*(2*l+2)*(2*l+3)
B=2*l*(2*l-1)*(j*(2*l+S.Rational(3,2))+kap*l)
C=-(2*l)*(2*l-1)*(2*l-2)*(2*l-3)/4
assert S.simplify(S.expand(lin(w**j*s**l)/(w**(j-1)*s**(l-2))-A*s**2-B*w*s-C*w**2))==0
for jj in range(1,7):
 for ll in range(7):
  pred=sum(c.subs({j:jj,l:ll})*w**a*s**b for c,a,b in [(A,jj-1,ll),(B,jj,ll-1),(C,jj+1,ll-2)] if b>=0)
  assert S.expand(lin(w**jj*s**ll)-pred)==0
print('monomial and boundary tests passed')
P=[(0,0,0,0),(0,0,1,0),(0,0,0,1),(0,1,0,2),(0,1,1,1),(1,1,0,2),(1,1,1,1),(1,1,2,0)]
Z=[(0,0,0,0),(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(1,1,2,0),(1,1,1,1),(1,1,0,2)]
def ub(op):
 a,b,c,d=op; E=a+b-c-d
 assert E>=-1 and max(a-1,0)+max(b-2,0)<=E+1,op
 return F(10)**(c-a-1)*F((a+1)**a*max(b,1)**b*2**max(b-2,0),4)
ops=set();bounds=[]
for a,b,c,d in P:
 total=0
 for aa,bb,cc,dd in Z:
  for i in range(min(cc,a)+1):
   for j0 in range(min(dd,b)+1):
    coef=comb(cc,i)*comb(dd,j0)*(factorial(a)//factorial(a-i))*(factorial(b)//factorial(b-j0))
    op=(aa+a-i,bb+b-j0,c+cc-i,d+dd-j0);ops.add(op)
    total+=coef*ub(op)
 bounds.append(total)
assert len(ops)==46
assert bounds==[F('0.91'),F('9.1'),F('0.91'),F('3.49'),F('34.9'),F('1.813'),F('18.13'),F('181.3')]
print('weighted operators:',len(ops),'bounds:',bounds)
rho=F(1,10000)
f=1+F('0.91')*rho;ell=F('10.01')*rho
Tdiff=F('0.91')*rho+F('3.3')*ell+2*(F('1.813')+2*F('18.13')+F('181.3'))*rho
Ddiff=Tdiff+F('0.91')*rho*(1+Tdiff)+F('2.52')*ell**2
B0=(f*(2*F('0.91')+4*F('9.1')+4*(F('3.49')+F('34.9')))*rho+F('4.2')*ell*F('0.91')*rho)/(4*(1-Ddiff))
A0=(F('0.91')*rho/2+F('1.2')*ell*B0)/(1-F('0.91')*rho)
assert Ddiff<F('0.047367') and 5*(A0+B0)+7*(A0+B0)**2<F(1,20)
print('T,Delta,a,B bounds',*[float(v) for v in (Tdiff,Ddiff,A0,B0)])
inv=F(100,53)
for n in [3,4,10,100]:
 delta=F(4,10**9*(n+1));eps=delta/5;M=F(n+1,20)
 r=inv*(F('0.22')*(1+delta)+M*delta/rho**2/(1-delta/rho))
 lip=inv*(F('0.22')*delta+4*M*delta/rho**2/(1-2*delta/rho))
 assert r<F('0.453') and lip<F('0.151')
 print(n,'map radius ratio',float(r),'Lipschitz',float(lip),'rescaled radius',float(eps)**.25/4)
