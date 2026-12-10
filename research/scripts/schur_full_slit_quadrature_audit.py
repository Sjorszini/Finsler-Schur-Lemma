import sympy as S
w,s=S.symbols('w s'); n=S.symbols('n'); b=S.Function('b')(s); g=S.Function('g')(s); M=1+s*b; B0=-S.diff(M,s)/M
B1=(2*S.diff(b,s)-8*g+4*s*S.diff(b,s,2)-8*s*S.diff(g,s)-4*b*b-2*s*b*S.diff(b,s))/(4*M)-B0*(b-5*s*S.diff(b,s)+6*s*g)/M
a1=S.diff(b,s)/2+b*B0
J0=-(n-1)*B0;J1=(n+1)*a1-(n+1)*B1+2*S.diff(B0,s)
R0=S.factor((n-1)*(3*B0+2*s*S.diff(B0,s)-s*B0**2))
R1=2*(a1+2*s*S.diff(a1,s)+(n+1)*B1)-J1-2*s*S.diff(J1,s)+2*(s*a1*J0+B0*(J0+2*s*(S.diff(J0,s)-J1)))-4*B0*(-2*s*a1-B0)+2*s*B0*(a1-B1+2*(S.diff(B0,s)-B1))+2*(n-2)*s*B0*(a1-B1)
u=S.Function('u')(s)
assert S.simplify(R0.subs(b,(u*u-1)/s).doit()+(n-1)*(6*S.diff(u,s)+4*s*S.diff(u,s,2))/u)==0
actual=R1-R1.subs(g,0).doit();beta=-2*(g+s*S.diff(g,s)+3*s*B0*g)/M
pred=(n+1)*(3*beta+2*s*S.diff(beta,s)+2*s*B0*beta)
assert S.simplify(actual-pred)==0
print('arbitrary axial data and j=2 quadrature check passed')
j=S.symbols('j',integer=True,positive=True); B0t,bt,btp=S.symbols('B0 beta beta_s');dj=n+2*j-3
terms=2*dj*bt+dj*bt+2*s*dj*btp+4*s*B0t*dj*(j-1)*bt-2*s*B0t*(2*j-1)*bt-2*(n-2)*s*B0t*bt
assert S.expand(terms-dj*(3*bt+2*s*btp+(4*j-6)*s*B0t*bt))==0
for dim in [3,4]:
 u=sum((-s*s/(16*(dim-1)))**m/(S.factorial(m)*S.rf(S.Rational(5,4),m)) for m in range(5))
 assert S.series(4*s*S.diff(u,s,2)+6*S.diff(u,s)+s*u/(dim-1),s,0,8).removeO()==0
 print(dim,'axis profile b1:',S.series((u*u-1)/s,s,0,8))
N=5; trunc=lambda x:S.series(x,s,0,N).removeO().expand()
bs=-s/20+7*s**3/7200-S.Rational(11,1123200)*s**5; M0=1+s*bs; V0=trunc(-S.diff(M0,s)/M0)
B1s=trunc(B1.subs({b:bs,g:0}).doit());a1s=trunc(a1.subs(b,bs).doit());J0s=-2*V0;J1s=4*a1s-4*B1s+2*S.diff(V0,s)
R1s=trunc(2*(a1s+2*s*S.diff(a1s,s)+4*B1s)-J1s-2*s*S.diff(J1s,s)+2*(s*a1s*J0s+V0*(J0s+2*s*(S.diff(J0s,s)-J1s)))-4*V0*(-2*s*a1s-V0)+2*s*V0*(a1s-B1s+2*(S.diff(V0,s)-B1s))+2*s*V0*(a1s-B1s))
F2=trunc(1+s*bs-R1s)
v=trunc(F2/M0/8);beta=trunc(M0*sum(v.coeff(s,i)*s**i/(S.Rational(3,2)+i) for i in range(N)))
v=trunc(beta/M0**2);b2=trunc(-M0**3/2*sum(v.coeff(s,i)*s**i/(1+i) for i in range(N)))
print('b2 through cubic:',S.series(b2,s,0,4))
assert b2.coeff(s,0)==-S.Rational(29,480);assert b2.coeff(s,2)==S.Rational(1721,403200)
E=R1-S.diff(R0,s)-b*R0
c,d,k=S.symbols('c d k')
ee=E.subs({b:c,g:d}).doit()
print('f(w) first residual:',S.factor(ee))
assert S.simplify(ee.subs(d,-c*c*(n-2)/(3*(n+1)))+2*c**3*s*(n-2)*(c*s+19)/(3*(c*s+1)**3))==0
for name,bb in [('one pole',1/(1+d*s)),('linear',1+d*s),('exponential',S.exp(d*s))]:
 ee=E.subs({b:bb,g:0}).doit();e0=S.factor(ee.subs(s,0))
 for dd in S.solve(e0,d): print(name,'d',dd,'next residual',S.factor(S.diff(ee,s).subs({s:0,d:dd})))
bb=1/(1+d*s);gg=(k-1)/(2*k)/(1+d*s)**2
num=S.Poly(S.factor(S.together(E.subs({b:bb,g:gg}).doit())).as_numer_denom()[0],s)
cs=list(reversed(num.all_coeffs()));ds=S.solve(cs[0],d)[0]
print('power ansatz d:',ds,'highest coefficient:',S.factor(cs[-1].subs(d,ds)))
for kk in [-(n+1)/(2*n-1),3*(n+1)/(5*n-1),2*(n+1)/(7*n-2)]:
 print('k',kk,'next residual coefficient',S.factor(cs[1].subs(d,ds).subs(k,kk)))
