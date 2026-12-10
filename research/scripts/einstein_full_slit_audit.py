import sympy as S
z=S.symbols('z',positive=True); n,k=S.symbols('n k'); q=S.sqrt(1+2*z*z); p=(q+1)**2/4
d=S.diff(p,z);e=S.diff(d,z);W=2*p*e-d*d
U=q/2-z*z; H=z/2+z**3
assert S.simplify(U-(1-p*e/W))==0
assert S.simplify(H-p*d/W)==0
R=(n-1)*(U**2+2*H*S.diff(U,z))+2*H*S.diff(H,z,2)-S.diff(H,z)**2+2*(n-2)*H*S.diff(H,z)/z-3*(n-2)*H**2/z**2
T=-(n-1)*U-S.diff(H,z)-(n-2)*H/z
assert S.simplify(R-(5-n)*z*z/2)==0
assert S.simplify(T+(n-1)*p-(n-5)*z*z/2)==0
print('critical Randers exact curvature in all dimensions verified',flush=True)
a=S.symbols('a',real=True); b=S.symbols('b',positive=True); c,d,e=S.symbols('c d e',real=True)
y=S.Matrix([a,b,c,d,e]); r2=b*b+c*c+d*d+e*e; A=a*a+2*r2; F=(S.sqrt(A)+a)/2; L=F**2
G=S.Matrix([a*F-A/2,b*F,c*F,d*F,e*F]); at={c:0,d:0,e:0}
g=S.hessian(L,list(y))/2
err=(g*(a*y-G)-L*S.Matrix([1,0,0,0,0])/2).subs(at)
assert all(S.simplify(x)==0 for x in err)
N=G.jacobian(list(y)); div=S.trace(N)
ric=2*sum(G[i]*S.diff(div,y[i]) for i in range(5))-S.trace(N*N)
lin=2*G[0]-a*div
assert S.simplify(ric.subs(at))==0
assert S.simplify((lin+4*L).subs(at))==0
print('direct 5D canonical spray and Ricci checked at arbitrary signed a, positive radial b',flush=True)
assert g.subs({b:0,c:0,d:0,e:0,a:-1})==S.zeros(5)
assert S.simplify(L.subs({a:0,c:0,d:0,e:0})-b*b/2)==0
c4,c6=S.symbols('c4 c6'); p0=1+z*z+c4*z**4+c6*z**6
u=S.series(1-p0*S.diff(p0,z,2)/(2*p0*S.diff(p0,z,2)-S.diff(p0,z)**2),z,0,7).removeO()
h=S.series(p0*S.diff(p0,z)/(2*p0*S.diff(p0,z,2)-S.diff(p0,z)**2),z,0,8).removeO()
rr=(n-1)*(u*u+2*h*S.diff(u,z))+2*h*S.diff(h,z,2)-S.diff(h,z)**2+2*(n-2)*h*S.diff(h,z)/z-3*(n-2)*h*h/z**2
ss=-(n-1)*u-S.diff(h,z)-(n-2)*h/z
co=S.expand(rr+k*ss+k*(n-1)*p0)
assert S.factor(co.coeff(z,2)-(k-1)*(2*(n+1)*c4+n-2))==0
assert S.factor(co.coeff(z,4).subs({k:3,c4:-(n-2)/(2*(n+1))})-3*(n-5)*(n-2)*(n-1)/(2*(n+1)**2))==0
print('axis coefficient and k=3 resonance checked',flush=True)
