"""Exact coefficient checks for the dimension-three normalized spherical Ricci equation."""
import sympy as S
from sympy.polys.rings import ring
from sympy.polys.domains import QQ
K=QQ.poly_ring('a','b','c','d')
R,w,s=ring('w,s',K)
a,b,c,d=K.gens
N=4
def trunc(p,k=N):return R.from_dict({ij:v for ij,v in p.items() if sum(ij)<=k})
def inv(p):
    p=trunc(p); q=1-p; assert p.get((0,0),0)==1
    out=R.one; term=R.one
    for _ in range(N):term=trunc(term*q);out+=term
    return out
def ric(f,n=3):
    fw=f.diff(w);fs=f.diff(s); ell=fs-fw
    T=f+(w-s)*ell+2*w*s*(ell.diff(s)-ell.diff(w));D=trunc(f*T-w*s*ell**2)
    B=trunc((f*(2*fs-4*fw+4*s*(fs.diff(s)-fs.diff(w)))-2*s*ell*fs)*inv(D)/4)
    A=trunc((fs/2-w*ell*B)*inv(f));J=(n+1)*A-(n-1)*B+2*w*(B.diff(s)-B.diff(w))
    R0=2*(A+2*s*A.diff(s)+2*w*B.diff(w)+(n-1)*B)-J-2*s*J.diff(s)+2*(s*A*J+w*B*(J+2*s*(J.diff(s)-J.diff(w))))-4*s*A*A-4*w*B*(A+2*s*(A.diff(s)-A.diff(w))-B)-s*(A-B+2*w*(B.diff(s)-B.diff(w)))**2-(n-2)*s*(A-B)**2
    return trunc(R0*inv(f),3)
def residuals(f):
    q=ric(f)
    return {(m,j):S.factor(K.to_sympy(q.get((j,m-j),K.zero)-S.binomial(m,j)*q.get((0,m),K.zero))) for m in range(1,4) for j in range(1,m+1)}
aa,bb,cc,dd=S.symbols('a b c d')
e=residuals(1+w*(a+b*s+c*s*s+d*s**3))
assert S.expand(e[1,1]-(-2*aa**2+29*bb))==0
assert S.expand(e[2,1]-2*(aa**3-92*aa*bb+87*cc))==0
assert S.expand(e[2,2]-(4*aa**3-9*aa*bb+36*cc))==0
assert S.factor(e[2,2].subs({bb:2*aa**2/29,cc:155*aa**3/2523}))==4702*aa**3/841
print('two-term radial residuals:',e)
e=residuals(1+a*w+b*w*s+c*w*w)
assert S.expand(e[1,1]-(-2*aa**2+29*bb-24*cc))==0
assert S.expand(e[2,1]-2*aa*(aa**2-92*aa*bb+88*cc))==0
assert S.expand(e[2,2]-aa*(4*aa**2-9*bb-4*cc))==0
assert S.factor(e[2,2].subs({bb:19*aa**2/43,cc:155*aa**2/344}))==-153*aa**3/86
assert S.factor(e[3,1].subs({aa:0,cc:29*bb/24}))==241*bb**2/3
print('quadratic radial residuals:',e)
u=w+s
lam=trunc(-2*(3+2*u)*inv(1+u)*inv(1+u),3)
f=R.one
for j in range(20):
    resid=trunc((ric(f)-lam)*f,3)
    if not resid:break
    change=R.from_dict({(i+1,l):v/((i+1)**2*(2*l+2)*(2*l+3)) for (i,l),v in resid.items()})
    f=trunc(f+change,4)
assert not resid
print('stabilized',j,'profile',f)
x=S.symbols('x',positive=True); M=1+x*x
beta=M/(4*x**3)*(S.atan(x)-x/M)
b2=-M**3/(4*x*x)*(S.Rational(3,2)-S.atan(x)/x-S.atan(x)**2/2-1/(2*M))
assert S.simplify(x*S.diff(beta,x)+(3-2*x*x/M)*beta-1/(2*M))==0
assert S.simplify(x*S.diff(b2,x)/2+(1-3*x*x/M)*b2+M*beta/2)==0
print('b2',S.series(b2,x,0,8))
