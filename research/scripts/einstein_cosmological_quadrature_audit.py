import sympy as s
T,w=s.symbols('T w'); A=s.Function('A')(T); H=s.diff(A,T)/A; b=s.Function('b')(T); c=s.Function('c')(T); u0=A**-2
tr=lambda e,n=3:s.series(e,w,0,n).removeO().expand()
f=1-u0*w/2-u0*b*w*w/4
lU=s.log(u0)+tr(s.log(1+b*w+c*w*w)); lV=s.log(u0)+tr(s.log(1+b*w/3+c*w*w/5)); lf=tr(s.log(f))
lam=3*(s.diff(H,T)+H**2)
R=tr(s.Rational(3,2)*s.diff(lf,T,2)-s.diff(lU,T,2)/2-s.diff(lV,T,2)+(s.diff(lU,T)**2+2*s.diff(lV,T)**2-3*s.diff(lf,T)**2)/4-lam*f**2)
assert s.simplify(R.coeff(w,1)-s.Rational(9,2)*u0*s.diff(H,T)+s.Rational(5,6)*(s.diff(b,T,2)+2*H*s.diff(b,T)))==0
assert s.simplify(s.diff(R.coeff(w,2),s.diff(c,T,2))+s.Rational(7,10))==0
assert s.simplify(s.diff(R.coeff(w,2),s.diff(c,T))+s.Rational(7,5)*H)==0
assert s.diff(R.coeff(w,2),c)==0
q=s.symbols('q'); P,d,e,Pt,dt=s.symbols('P d e Pt dt',nonzero=True)
D=P*d+2*q*P*e-q*d*d
U=((d+2*q*e)*(Pt-2*q*dt)+4*q*q*e*dt)/(4*D)
V=(2*q*e*(Pt-2*q*dt)+2*(P-q*d+2*q*q*e)*dt)/(4*D)
lq=d/P; lqq=e/P-lq*lq; lt=Pt/P; ltq=dt/P-lq*lt
Den=lq+2*q*lqq+q*lq*lq
assert s.simplify(U-(lt*(lq+2*q*lqq)-2*q*lq*ltq)/(4*Den))==0
assert s.simplify(V-((lq+q*lqq)*lt+(1-q*lq)*ltq)/(2*Den))==0
m,Q,Qp,eta=s.symbols('m Q Qp eta', nonzero=True)
lq=-m/eta; lqq=m/eta**2; lt=m*Qp/eta; ltq=-m*Qp/eta**2
numU=s.factor(lt*(lq+2*(Q+eta)*lqq)-2*(Q+eta)*lq*ltq)
numV=s.factor((lq+(Q+eta)*lqq)*lt+(1-(Q+eta)*lq)*ltq)
assert s.simplify(eta**3*numU).subs(eta,0)==0 and s.simplify(eta**3*numV).subs(eta,0)==0
print('quadrature and pole checks passed')
# Temporal Randers elimination
x,c,h,cp,cpp,hp=s.symbols('x c h cp cpp hp',nonzero=True)
Dt=lambda g:s.diff(g,x)*h*(x*x-1)/x+s.diff(g,c)*cp+s.diff(g,cp)*cpp+s.diff(g,h)*hp
f=1-c+c/x
lf=Dt(f)/f; lu=cp/c+2*h-3*Dt(x)/x; lv=cp/c+2*h-Dt(x)/x
lam=(s.Rational(3,2)*Dt(lf)-Dt(lu)/2-Dt(lv)+(lu**2+2*lv**2-3*lf**2)/4)/f**2
l0=s.factor(lam.subs(x,1)); n=s.Poly(s.together(lam-l0).as_numer_denom()[0],x)
print('f-root numerator',s.factor(n.as_expr().subs(x,c/(c-1))))
rel=s.factor(s.solve(Dt(f).subs(x,c/(c-1)),cp)[0])
rel2=s.diff(rel,c)*rel+s.diff(rel,h)*hp
n2=s.Poly(s.factor(n.as_expr().subs({cpp:rel2,cp:rel},simultaneous=True)),x)
hh=s.solve(n2.nth(2),hp)[0]
print('x2 determines hp:',hh,'x3 reduced:',s.factor(n2.nth(3).subs(hp,hh)))
print('exception c=5/9:',s.factor(n2.nth(2).subs(c,s.Rational(5,9))))
for val in (s.Rational(1,2),1): print('c=',val,'residual=',s.factor((lam-l0).subs({c:val,cp:0,cpp:0})))
