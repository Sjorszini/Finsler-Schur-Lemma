"""Rational angular coefficients for K(r)=r/(1+r²), via exact quadratures.
The default computes through b5. Higher orders may take substantially longer.
"""
import sympy as S
from sympy.integrals.rationaltools import ratint
s,r=S.symbols('s r')
N=1
def add(*ls):
    return [S.cancel(sum(l[j] for l in ls)) for j in range(N+1)]
def scale(l,c):
    return [S.cancel(c*v) for v in l]
def mul(*ls):
    out=[S.S(1)]+[S.S(0)]*N
    for l in ls:
        out=[S.cancel(sum(out[i]*l[j-i] for i in range(j+1)))
             for j in range(N+1)]
    return out
def div(l,d):
    out=[]
    for j in range(N+1):
        out.append(S.cancel((l[j]-sum(d[i]*out[j-i]
                        for i in range(1,j+1)))/d[0]))
    return out
def dw(l):
    return [(j+1)*l[j+1] for j in range(N)]+[S.S(0)]
def ds(l):
    return [S.cancel(S.diff(x,s)) for x in l]
def W(l):
    return [S.S(0)]+l[:-1]
def E(l):
    return [j*x for j,x in enumerate(l)]
def calc(f):
    fw,fs=dw(f),ds(f)
    ell=add(fs,scale(fw,-1))
    T=add(f,W(ell),scale(ell,-s),
          scale(add(W(ds(ell)),scale(E(ell),-1)),2*s))
    D=add(mul(f,T),scale(W(mul(ell,ell)),-s))
    B=div(add(mul(f,add(scale(fs,S.Rational(1,2)),scale(fw,-1),
                       scale(ds(ell),s))),scale(mul(ell,fs),-s/2)),D)
    a=div(add(scale(fs,S.Rational(1,2)),scale(W(mul(ell,B)),-1)),f)
    U=lambda l:add(W(ds(l)),scale(E(l),-1))
    V=lambda l:scale(U(l),s)
    J=add(scale(a,4),scale(B,-2),scale(U(B),2))
    b=add(a,scale(B,-1))
    c=add(b,scale(U(B),2))
    return add(scale(add(a,scale(ds(a),2*s),scale(E(B),2),scale(B,2)),2),
               scale(J,-1),scale(ds(J),-2*s),
               scale(mul(a,J),2*s),scale(mul(B,add(W(J),scale(V(J),2))),2),
               scale(mul(a,a),-4*s),
               scale(mul(B,add(W(a),scale(V(a),2),scale(W(B),-1))),-4),
               scale(mul(c,c),-s),scale(mul(b,b),-s))
def residue_i(expr):
    num,den=S.fraction(S.cancel(expr))
    den0=S.Poly(den,r)
    q=S.Poly(r*r+1,r)
    pole=0
    while True:
        d,rem=S.div(den0,q)
        if rem.as_expr()!=0:
            break
        pole+=1
        den0=d
    if not pole:
        return 0
    t=S.symbols('t')
    num=S.Poly(num.subs(r,t+S.I),t)
    den=S.Poly(S.expand(den0.as_expr().subs(r,t+S.I)*(t+2*S.I)**pole),t)
    coeff=[]
    for j in range(pole):
        coeff.append(S.simplify((num.nth(j)-sum(den.nth(i)*coeff[j-i]
                                          for i in range(1,j+1)))/den.nth(0)))
    return coeff[-1]
M=(1+s)**-2
Lam=4*(3-s)/(1+s)**2
fs=[S.S(1),S.cancel((M-1)/s)]
for j in range(2,6):
    N=j-1
    F=S.cancel(sum(S.diff(Lam,s,i)/S.factorial(i)*fs[N-i]
                   for i in range(N+1))-calc(fs)[N])
    integrand=S.cancel(r**2*F.subs(s,r*r)/(2*j*M.subs(s,r*r)**(2*j-3)))
    assert residue_i(integrand)==0
    I=ratint(integrand,r)
    I=S.cancel(I-I.subs(r,0))
    beta=S.cancel(M.subs(s,r*r)**(2*j-3)*I/r**3).subs(r**2,s)
    beta=S.cancel(beta)
    integ2=S.cancel(beta/M**(2*j-2))
    assert S.denom(integ2).is_number
    I2=ratint(integ2,s)
    I2=S.cancel(I2-I2.subs(s,0))
    bj=S.factor(-M**(2*j-1)*I2/(j*s))
    assert S.cancel(bj/M**(2*j-1)).is_polynomial(s)
    fs.append(bj)
    print('j=',j,'denominator=',S.factor(S.denom(bj)),flush=True)
    if j<=3:
        print('b_j=',bj,flush=True)
