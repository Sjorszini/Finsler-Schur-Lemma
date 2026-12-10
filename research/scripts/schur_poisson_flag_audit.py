import sympy as s
F,r=s.symbols('F r', nonzero=True)
w=s.Matrix(s.symbols('w1 w2')); W=s.Matrix(s.symbols('W1 W2'))
H=s.Matrix([[s.Symbol('H11'),s.Symbol('H12')],[s.Symbol('H12'),s.Symbol('H22')]])
m=s.Matrix([[F,*w]])/r
c=s.Matrix([[0,*W]])
b=(W.T*w)[0]
E=s.Matrix([1,0,0]); W0=s.Matrix([0,*W]); HH=s.zeros(3); HH[1:,1:]=H
Fx=-F**2*c/(2*r)
N=-E*(b*m+F*c)/2+F*W0*m/2
Sm=Fx
Sc=s.Matrix([[0,*(H*w)]])
Sb=(w.T*H*w)[0]-F**2*(W.T*W)[0]/2
SW=s.Matrix([0,*(H*w)])
SN=-E*(Sb*m+b*Sm+F*Sc)/2+F*(SW*m+W0*Sm)/2
Gx=-E*(b*Fx+F*Sc)/2+F*W0*Fx/2+F**2*HH/4
R=2*Gx-SN-N*N
assert all(s.simplify(t)==0 for t in m*R)
assert all(s.simplify(t)==0 for t in R[1:,:]-F**2*HH[1:,:]/2+F*(H*w)*m/2)
assert s.simplify(s.trace(R)-F**2*s.trace(H)/2)==0
print('general 3D exact symbolic screen curvature, mR=0 and Ricci trace: verified')
x=s.symbols('t v z'); y=s.Matrix(s.symbols('a b c')); phi=1+x[1]**2+x[2]**2+x[1]**3/4
w=y[1:,:]; W=s.Matrix([s.diff(phi,z) for z in x[1:]])
r=s.sqrt(y[0]**2+phi*w.dot(w)); F=(r+y[0])/phi
G=s.Matrix([-F*W.dot(w)/2,*(F**2*W/4)])
N=G.jacobian(y); p={x[0]:0,x[1]:1,x[2]:2,y[0]:2,y[1]:1,y[2]:1}
Np=N.subs(p); Gp=G.subs(p); yp=y.subs(p)
R=2*G.jacobian(x).subs(p)-sum((yp[i]*N.diff(x[i]).subs(p)-2*Gp[i]*N.diff(y[i]).subs(p) for i in range(3)),s.zeros(3))-Np*Np
m=s.Matrix([[s.diff(F,z) for z in y]]).subs(p); V=s.Matrix([-1/F.subs(p),1,0]); Hess=s.hessian(phi,x[1:]).subs(p)
assert s.simplify((m*V)[0])==0
assert all(s.simplify(t)==0 for t in (R*V)[1:,:]-F.subs(p)**2*Hess*V[1:,:]/2)
assert s.simplify((m*R*V)[0])==0
print('direct coordinate test at rational point: verified')
