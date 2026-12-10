import sympy as s
coords=s.symbols('t u z v',real=True)
t,u,z,v=coords
a,b,c,d=s.symbols('a b c d',real=True)
ys=[a,b,c,d]; y=s.Matrix(ys)
r=s.symbols('r',positive=True)
for twist in (0,1):
    h=s.Matrix([[1,0,twist*u,0],[0,-1/(1-u*u),0,0],[twist*u,0,twist*u*u-(1-u*u),0],[0,0,0,-1]])
    hi=h.inv(); B=a+twist*u*c; q=(y.T*h*y)[0]; F=r+B
    def dy(f,i):return s.diff(f,ys[i])+s.diff(f,r)*s.diff(q,ys[i])/(2*r)
    def dx(f,i):return s.diff(f,coords[i])+s.diff(f,r)*s.diff(q,coords[i])/(2*r)
    def reduce(f):
        f=s.cancel(f);num,den=s.fraction(f)
        num=s.Poly(num,r).rem(s.Poly(r*r-q,r)).as_expr()
        return s.factor(num/den)
    Gamma=[[[s.simplify(sum(hi[i,k]*(s.diff(h[k,j],coords[l])+s.diff(h[k,l],coords[j])-s.diff(h[j,l],coords[k]))/2 for k in range(4))) for l in range(4)] for j in range(4)] for i in range(4)]
    Gh=s.Matrix([sum(Gamma[i][j][k]*y[j]*y[k]/2 for j in range(4) for k in range(4)) for i in range(4)])
    Y=s.Matrix([sum(Gamma[i][j][0]*y[j] for j in range(4)) for i in range(4)])
    xi=s.Matrix([1,0,0,0]); bv=s.Matrix([0,0,0,1]); sig=s.Integer(2)
    D=d*y+r*d*xi-r*F*hi*bv
    G=Gh+r*Y+D
    L0=-F**2
    g=s.Matrix(4,4,lambda i,j:dy(dy(L0,i),j)/2)
    rhs=s.Matrix([sum(y[j]*(dx(dy(L0,i),j)+(2*sig*dy(L0,i) if j==3 else 0)) for j in range(4))-dx(L0,i)-(2*sig*L0 if i==3 else 0) for i in range(4)])/4
    for i,e in enumerate(g*G-rhs):
        assert reduce(e)==0,(twist,i,reduce(e))
    print('canonical spray checked at arbitrary u, twist=',twist,flush=True)
    N=s.Matrix(4,4,lambda i,j:dy(G[i],j)); div=s.trace(N)
    ric=2*sum(dx(G[i],i) for i in range(4))-sum(y[i]*dx(div,i) for i in range(4))+2*sum(G[i]*dy(div,i) for i in range(4))-s.trace(N*N)
    assert reduce(ric+(1-s.Rational(twist,2))*F**2)==0
    print('Ricci identity checked at arbitrary u, twist=',twist,flush=True)
