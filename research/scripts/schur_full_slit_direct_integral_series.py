"""Exact total-degree-eight nonlinear integral iteration in dimension three."""
import sympy as S
w,s=S.symbols('w s')
N=8
class P:
    def __init__(self,x=0):
        self.v=x if isinstance(x,dict) else ({(0,0):S.sympify(x)} if x!=0 else {})
    def __add__(self,o):
        o=o if isinstance(o,P) else P(o);d=self.v.copy()
        for i,v in o.v.items():d[i]=d.get(i,0)+v
        return P({i:v for i,v in d.items() if v!=0})
    __radd__=__add__
    def __neg__(self):return P({i:-v for i,v in self.v.items()})
    def __sub__(self,o):return self+-o
    def __rsub__(self,o):return -self+o
    def __mul__(self,o):
        if not isinstance(o,P):return P({i:v*o for i,v in self.v.items() if v*o!=0})
        d={}
        for (i,j),v in self.v.items():
            for (a,b),z in o.v.items():
                if i+j+a+b<=N:d[i+a,j+b]=d.get((i+a,j+b),0)+v*z
        return P(d)
    __rmul__=__mul__
    def inv(self):
        a=self.v[0,0]; t=1-self*(1/a);r=P(1);p=P(1)
        for i in range(N):p=p*t;r=r+p
        return r*(1/a)
    def __truediv__(self,o):return self*o.inv() if isinstance(o,P) else self*(1/S.sympify(o))
    def __pow__(self,n):
        r=P(1)
        for i in range(n):r=r*self
        return r
    def d(self,i):return P({(a-(i==0),b-(i==1)):v*(a if i==0 else b) for (a,b),v in self.v.items() if (a if i==0 else b)})
    def simp(self):return P({i:S.factor(v) for i,v in self.v.items()})
    def coeff(self,a,b):return S.factor(self.v.get((a,b),0))
w0=P({(1,0):S.S.One});s0=P({(0,1):S.S.One})
def ric_ratio(f):
    n=3;w,s=w0,s0; fw=f.d(0); fs=f.d(1);ell=fs-fw
    T=f+(w-s)*ell+2*w*s*(ell.d(1)-ell.d(0));D=f*T-w*s*ell**2
    B=((f*(2*fs-4*fw+4*s*(fs.d(1)-fs.d(0)))-2*s*ell*fs)/(4*D)).simp()
    a=(fs/(2*f)-w*ell*B/f).simp();J=(n+1)*a-(n-1)*B+2*w*(B.d(1)-B.d(0))
    R=2*(a+2*s*a.d(1)+2*w*B.d(0)+(n-1)*B)-J-2*s*J.d(1)+2*(s*a*J+w*B*(J+2*s*(J.d(1)-J.d(0))))-4*s*a*a-4*w*B*(a+2*s*(a.d(1)-a.d(0))-B)-s*(a-B+2*w*(B.d(1)-B.d(0)))**2-(n-2)*s*(a-B)**2
    return (R/f).simp()
def I(g):
    return P({(j+1,l):v/((j+1)**2*(2*l+2)*(2*l+3)) for (j,l),v in g.v.items() if j+l+1<=N})
def expr(p):return S.Add(*(a*w**j*s**l for (j,l),a in p.v.items()))
def clean(p):return P({key:S.cancel(v) for key,v in p.v.items() if S.cancel(v)!=0})
def coeffs(p,m):return clean(P({key:v for key,v in p.v.items() if sum(key)<=m}))
def iterate():
    f=P(1);prev=f
    for i in range(1,21):
        R=clean(ric_ratio(f)*f); res=coeffs(R-(w0+s0)*f,N-1);f=clean(f+I(res))
        diff=clean(f-prev)
        print(i,'lowest changed degree',min((sum(key) for key in diff.v),default=None),'residual lowest degree',min((sum(key) for key in res.v),default=None),flush=True)
        if i in (1,2,6):print(' profile through degree 4',expr(coeffs(f,4)),flush=True)
        if not diff.v:break
        prev=f
    assert not diff.v
    assert expr(coeffs(f,2))==1-w*s/20-S.Rational(29,480)*w**2
    assert expr(coeffs(f,4))==1-w*s/20-S.Rational(29,480)*w**2+7*w*s**3/7200+S.Rational(1721,403200)*w**2*s**2+S.Rational(2003,403200)*w**3*s+S.Rational(44633,38707200)*w**4
    assert not coeffs(clean(ric_ratio(f)*f-(w0+s0)*f),N-1).v
    print('Exact residual vanishes through degree',N-1)
    print('Degree 6:',expr(P({key:v for key,v in f.v.items() if sum(key)==6})))
def composition_check():
    global N
    z=S.Symbol('g2');cs=[S.S.One];gs=[S.S.One,S.S.One,z];extras=[]
    for m in range(1,5):
        N=m+1;c=S.Symbol('c'+str(m));g=z if m==1 else S.Symbol('g'+str(m+1))
        gg=gs if m==1 else gs+[g]
        b=P({(0,i):v for i,v in enumerate(cs+[c])});f=P(0)
        for i,v in enumerate(gg):f=f+v*(w0*b)**i
        R=ric_ratio(f)
        eq=[S.factor(R.coeff(j,m-j)-S.binomial(m,j)*R.coeff(0,m)) for j in range(1,m+1)]
        sol=S.solve(eq if m==1 else [eq[0],eq[-1]],[c] if m==1 else [c,g])
        cs.append(S.factor(sol[c]))
        if m>1:gs.append(S.factor(sol[g]))
        if m>2:extras.extend(S.factor(e.subs(sol)) for e in eq[1:-1])
    pp=[S.together(e).as_numer_denom()[0] for e in extras]
    assert S.gcd(pp[0],pp[1]).is_constant()
    print('Separated composition constraints:',extras)
if __name__=='__main__':
    iterate()
    composition_check()
