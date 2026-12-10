import sympy as S
for n in (4,5,6,7,8):
    m=n-3
    coords=S.symbols('t z:'+str(n-1), real=True); t=coords[0]; z=coords[1:]; y=S.Matrix(S.symbols('y:'+str(n),real=True)); E=S.eye(n)[:,0]
    r=S.sqrt(y.dot(y)); a=y[0]; P=r+a
    for u in [-S.log(sum(zj*zj for zj in z)), -S.log(t)/2]+([t*t-S.log(sum(zj*zj for zj in z))] if n==5 else []):
        W=S.Matrix([S.diff(u,x) for x in coords]); c=W[0]; b=W.dot(y); H=S.hessian(u,coords); h=W.dot(W); lap=S.trace(H)
        point={t:S.Integer(2),**dict(zip(z,[S.Integer(2)]+[S.Integer(0)]*(n-2))),**dict(zip(y,[S.Integer(3),S.Integer(4)]+[S.Integer(0)]*(n-2)))}
        G=(b+r*c)*y+r*b*E-r*P*W
        N=G.jacobian(y); J=S.trace(N)
        R=(2*sum(S.diff(G[i],coords[i]) for i in range(n))-sum(y[i]*S.diff(J,coords[i]) for i in range(n))+2*sum(G[i]*S.diff(J,y[i]) for i in range(n))-S.trace(N*N)).subs(point)
        target=(2*P*(P*h-2*c*b-r*lap)+m*((b+r*c)**2-2*h*r*P-(y.T*H*y)[0]-r*(E.T*H*y)[0])).subs(point)
        assert S.simplify(R-target)==0,(n,u,R,target)
        if u==-S.log(sum(zj*zj for zj in z)):
            K=(7-n)*h/2
        elif u==-S.log(t)/2:
            K=-(n-1)*c*c
        else:
            K=sum(W[i]**2 for i in range(1,n))-2*H[0,0]
        assert S.simplify(R-(K*P**2).subs(point))==0,(n,u,R,K)
        print(n,u,'Ric/P²=',S.simplify(R/P.subs(point)**2),flush=True)
