"""Exact audit of the full-slit spherical Ricci reduction and linear inverse."""
import sympy as S
w,s,n=S.symbols('w s n',real=True)
def invariant_ric(f,n):
    fw=S.diff(f,w); fs=S.diff(f,s); ell=fs-fw
    T=f+(w-s)*ell+2*w*s*(S.diff(ell,s)-S.diff(ell,w))
    Delta=f*T-w*s*ell**2
    B=(f*(2*fs-4*fw+4*s*(S.diff(fs,s)-S.diff(fs,w)))-2*s*ell*fs)/(4*Delta)
    a=fs/(2*f)-w*ell*B/f
    j=(n+1)*a-(n-1)*B+2*w*(S.diff(B,s)-S.diff(B,w))
    R=2*(a+2*s*S.diff(a,s)+2*w*S.diff(B,w)+(n-1)*B)-j-2*s*S.diff(j,s)
    R+=2*(s*a*j+w*B*(j+2*s*(S.diff(j,s)-S.diff(j,w))))
    R-=4*s*a*a+4*w*B*(a+2*s*(S.diff(a,s)-S.diff(a,w))-B)
    R-=s*(a-B+2*w*(S.diff(B,s)-S.diff(B,w)))**2+(n-2)*s*(a-B)**2
    return R,a,B
h=S.Function('h')(w,s)
a=S.diff(h,s)/2
B=S.diff(h,s)/2-S.diff(h,w)+s*(S.diff(h,s,2)-S.diff(h,s,w))
j=(n+1)*a-(n-1)*B+2*w*(S.diff(B,s)-S.diff(B,w))
lin=S.expand(2*(a+2*s*S.diff(a,s)+2*w*S.diff(B,w)+(n-1)*B)-j-2*s*S.diff(j,s))
jj,ll=S.symbols('j l',integer=True,positive=True)
mon=w**jj*s**ll; kap=(n-1)/2
A=-jj*(jj-1+kap)*(2*ll+2)*(2*ll+3)
Bc=2*ll*(2*ll-1)*(jj*(2*ll+S.Rational(3,2))+kap*ll)
C=-S.Rational(1,4)*(2*ll)*(2*ll-1)*(2*ll-2)*(2*ll-3)
check=S.expand(S.powsimp(S.expand((lin.subs(h,mon).doit()-(A*w**(jj-1)*s**ll+Bc*w**jj*s**(ll-1)+C*w**(jj+1)*s**(ll-2)))/w**(jj-1)/s**(ll-2)),force=True))
assert check==0, check
print('Symbolic monomial linearization: passed',flush=True)
first=-w*s/(10*(n-1))-(11*n-4)*w*w/(60*(n*n-1))
assert S.simplify(lin.subs(h,first).doit()-w-s)==0
print('Leading profile coefficient:',first,flush=True)
# Full coordinate audit at arbitrary rational point using local jets.
def direct_at(f,n,x0,y0):
    x=S.symbols('x:'+str(n)); y=S.symbols('y:'+str(n)); xx=sum(t*t for t in x); yy=sum(t*t for t in y); xy=sum(t*u for t,u in zip(x,y))
    sv=xy**2/yy; wv=xx-sv
    L=yy*f.subs({w:wv,s:sv},simultaneous=True)
    point=dict(zip(x+y,x0+y0)); coords=x+y
    from functools import lru_cache
    @lru_cache(None)
    def deriv(ids):
        if not ids:return L
        return S.diff(deriv(ids[:-1]),coords[ids[-1]])
    @lru_cache(None)
    def val(ids):return deriv(tuple(sorted(ids))).subs(point)
    def dL(*ids):return val(tuple(sorted(ids)))
    def g(ids):return S.Matrix(n,n,lambda i,j:dL(n+i,n+j,*ids)/2)
    def rhs(ids):
        def entry(i):
            v=sum(y0[a]*dL(a,n+i,*ids) for a in range(n))-dL(i,*ids)
            for k,idx in enumerate(ids):
                if idx>=n:v+=dL(idx-n,n+i,*ids[:k],*ids[k+1:])
            return v/4
        return S.Matrix([entry(i) for i in range(n)])
    g0=g(()); inv=g0.inv(); G=inv*rhs(())
    dG=[inv*(rhs((i,))-g((i,))*G) for i in range(2*n)]
    @lru_cache(None)
    def d2G(i,j):return inv*(rhs((i,j))-g((i,j))*G-g((i,))*dG[j]-g((j,))*dG[i])
    N=S.Matrix.hstack(*dG[n:]); divx=sum(dG[i][i] for i in range(n))
    R=2*divx-sum(y0[j]*d2G(j,n+i)[i] for i in range(n) for j in range(n))+2*sum(G[j]*d2G(n+j,n+i)[i] for i in range(n) for j in range(n))-S.trace(N*N)
    return G,R
f=1+S.Rational(1,5)*w+S.Rational(1,7)*s+S.Rational(2,13)*w*s-S.Rational(1,11)*w*w+S.Rational(1,19)*s*s
x0=list(map(S.Rational,['1/5','1/7','-1/4'])); y0=list(map(S.Rational,['2','-1','1']))
Y=sum(z*z for z in y0); zy=sum(a*b for a,b in zip(x0,y0)); z2=zy**2/Y; wp=sum(x*x for x in x0)-z2
R,a,B=invariant_ric(f,3); sub={w:wp,s:z2}; ar=a.subs(sub);br=B.subs(sub)
Gref=S.Matrix([ar*zy*y0[i]+br*(Y*x0[i]-zy*y0[i]) for i in range(3)])
Rref=Y*R.subs(sub)
G,Rd=direct_at(f,3,x0,y0)
assert all(S.simplify(c)==0 for c in G-Gref)
assert S.simplify(Rd-Rref)==0
print('Exact direct coordinate spray and Ricci check: passed',flush=True)
print('Ricci at test point:',float(Rd),flush=True)
