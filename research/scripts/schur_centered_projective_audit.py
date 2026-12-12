"""Exact coefficient check for centered spherical projective rigidity."""
import sympy as s
x=s.symbols('x')
K,b=s.symbols('K b')
N=4
def mul(*args):
    out=[s.S(1)]+[s.S(0)]*N
    for ar in args:
        out=[s.expand(sum(out[i]*ar[j-i] for i in range(j+1)))
             for j in range(N+1)]
    return out
def add(*args):
    return [s.expand(sum(ar[i] for ar in args)) for i in range(N+1)]
def scale(ar,c):
    return [s.expand(c*i) for i in ar]
def shift(ar):
    return ar[1:]+[s.S(0)]
def E(ar):
    return [s.expand(i*p-x*s.diff(p,x)) for i,p in enumerate(ar)]
def diff(ar):
    return [i*ar[i] for i in range(1,N+1)]+[s.S(0)]
def p(m):
    return s.expand((2*m+1)*sum((-1)**l*s.binomial(m,l)*(1-x)**(l+1)
               /s.Integer(2*l+1) for l in range(m+1))+x**(m+1))
A=[s.S(1),K]+[s.S(0)]*(N-1)
D=[s.S(1),s.S(0),b*p(2)]+[s.S(0)]*(N-2)
L=[-2*K]+[s.S(0)]*N
for m in range(2,5):
    a,c,l=s.symbols('a c l')
    A[m]=a
    L[m-1]=l
    if m>2:
        D[m]=c*p(m)
    ED=E(D)
    EED=E(ED)
    ric=add(scale(diff(A),x-2),scale(shift(A),-x))
    d2=add(scale(shift(mul(A,add(scale(EED,2),scale(ED,-1)))),2*(1-x)),
           scale(mul(diff(A),ED),2*(1-x)),scale(shift(mul(A,ED)),2*x))
    R=add(mul(ric,D,D),scale(shift(mul(A,ED,ED)),6*(1-x)),
          scale(mul(d2,D),-1),scale(mul(L,D,D,D,D),-1))[m-1]
    R=s.Poly(R,x)
    eq=[R.nth(1),R.nth(0)] if m==2 else [R.nth(m-1),R.nth(1),R.nth(0)]
    sol=s.solve(eq,[a,l] if m==2 else [a,c,l])
    print('order',m-1,sol)
    extra=[s.factor(co.subs(sol)) for (i,),co in R.terms() if i not in (0,1,m-1)]
    assert extra==([] if m<4 else [320*b**2])
    A[m]=s.factor(a.subs(sol))
    L[m-1]=s.factor(l.subs(sol))
    if m>2:
        D[m]=s.factor(c.subs(sol))*p(m)
print('obstruction:',extra)
