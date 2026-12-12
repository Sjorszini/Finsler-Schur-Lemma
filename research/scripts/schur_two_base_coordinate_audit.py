"""Independent Cartesian verification of the full-slit linearized solution."""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
R,*d=ring('dx1,dx2,dy1,dy2,dy3',QQ); zero=(0,)*5
cut=lambda p,N=4:R.from_dict({k:a for k,a in R(p).items() if sum(k)<=N})
val=lambda p:R(p).get(zero,QQ.zero)
def mul(*args,N=4):
    p=R.one
    for a in args:p=cut(p*a,N)
    return p
def inv(p,N=4):
    c=val(p);z=1-p/c;v=R.one;w=R.one
    for _ in range(N):w=mul(w,z,N=N);v+=w
    return v/c
# Ascending polynomial coefficients of A,B,C; divide by indicated denominators.
A=[-128555908154,286393241339,1537038438031,-3904019912913,-10768883383201,21870797390009,15784161687929,-53857604843695,23496435095775,25040866357080,-29131096209180,10821698877780,-1414089306000]
B=[89329872572,29247287895,-2085018201613,466212397631,14646333241809,-10824231589523,-25932222230095,31494349032885,3743226445035,-19440668776200,9407609571780,-1414089306000]
C=[-1279770316,-13357545601,45932572243,82343980668,-404692298658,-43435050509,718455913671,-257007356538,-318980875692,228386293308,-40402551600]
def evalp(coeffs,t,den):
    out=R.zero
    for a in coeffs[::-1]:out=mul(out,t)+QQ(a,den)
    return out
def check(x0,y0):
    x=[R(QQ(a))+b for a,b in zip(x0,d[:2])]
    y=[R(QQ(a))+b for a,b in zip(y0,d[2:])]
    v=cut(y[0]**2+y[1]**2);c=cut(y[2]**2);rr=v+c;t=mul(c,inv(rr))
    u=cut(x[0]**2+x[1]**2);b=cut(x[0]*y[0]+x[1]*y[1])
    P=cut(c*c+2*c*v+v*v/2)
    l=mul(rr,u,u,evalp(A,t,2934867801600))+mul(u,b,b,evalp(B,t,1467433900800))+mul(b,b,b,b,inv(rr),evalp(C,t,83853365760))
    # M=P g0/L0; M^-1=g0^-1/L0. Direct Cartesian jets.
    M=[[cut(P.diff(d[2+i]).diff(d[2+j])/4-mul(P.diff(d[2+i]),P.diff(d[2+j]),inv(P),N=2)/8,2) for j in range(3)] for i in range(3)]
    rhs=[cut((sum((y[k]*l.diff(d[k]).diff(d[2+i]) for k in range(2)),R.zero)-(l.diff(d[i]) if i<2 else 0))/2,2) for i in range(3)]
    M0=S.Matrix([[val(M[i][j]) for j in range(3)] for i in range(3)]).inv()
    G=[R.zero]*3
    for n in range(3):
        res=[cut(rhs[i]-sum((M[i][j]*G[j] for j in range(3)),R.zero),n) for i in range(3)]
        assert all(all(sum(key)==n for key in p) for p in res)
        G=[G[i]+sum((R(QQ.convert(M0[i,j]))*res[j] for j in range(3)),R.zero) for i in range(3)]
    tr=sum((G[i].diff(d[2+i])+mul(G[i],P.diff(d[2+i]),inv(P),N=1)/2 for i in range(3)),R.zero)
    ric=sum(val(G[i].diff(d[i]))-val(y[i])*val(tr.diff(d[i]))/2 for i in range(2))
    assert ric==val(u),(x0,y0,ric,val(u))
    print('x',x0,'y',y0,'delta Ric/L0 =',ric,flush=True)
if __name__=='__main__':
    for x,y in [([1,2],[2,1,3]),([QQ(1,3),QQ(-1,4)],[1,1,-1]),([2,1],[0,0,1]),([QQ(1,2),1],[1,0,0]),([0,2],[0,1,2]),([0,0],[1,1,1])]:check(x,y)
