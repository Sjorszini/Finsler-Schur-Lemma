"""Finite axial range matrices for the local degreewise right inverse.
All arithmetic exact. Run for specific m or default m=2,3,4,5.
See FINSler-RICCI-SCHUR-TWO-BASE-RIGHT-INVERSE.md.
"""
import sympy as S
from sympy.polys.rings import ring
from sympy import QQ
R,u,b,v=ring('u,b,v',QQ)
N=20
cut=lambda f:R.from_dict({ij:a for ij,a in R(f).items() if ij[1]+2*ij[2]<=2*N+4})
def inv(f):
    c=f.get((0,0,0),0);assert c
    g=1-f/c;term=R.one;out=term
    for _ in range(N+3):
        term=cut(term*g);out+=term
    return out/c
P=1+2*v+v*v/2;E=4+10*v+8*v*v+5*v**3+v**4
A=2*inv(2+v);B=cut(8*(1+v)*inv(2+v)*inv(E));C=-4*v*inv(E);D=(4+6*v+6*v*v+v**3)*inv(E)
logv=cut((2+v)*inv(P)/2);logc=cut((1+v)*inv(P))
Dx=lambda f:2*b*f.diff(u)+v*f.diff(b)
Dv=lambda f:f.diff(v)+cut(logv*f)
Dc=lambda f:-f/2-v*f.diff(v)-b*f.diff(b)/2+cut(logc*f)
def curvature(l):
    X=Dx(l.diff(b))-2*l.diff(u);Y=2*Dx(l.diff(v));Z=2*Dx(l-v*l.diff(v)-b*l.diff(b)/2)
    gx=cut(A*X/2);gy=cut((A*Y+B*(b*X+v*Y)+C*Z)/2);gz=cut((C*(b*X+v*Y)+D*Z)/2)
    J=u*gx.diff(b)+2*b*Dv(gx)+2*gy+b*gy.diff(b)+2*v*Dv(gy)+gz+2*Dc(gz)
    return cut(2*gx+2*u*gx.diff(u)+b*gx.diff(b)+Dx(gy)-Dx(J)/2)

def mat(m,k):
    cols=[(kk,j, u**(m-j)*b**(2*j)*v**(kk-j)) for kk in range(k+1) for j in range(min(m,kk)+1)]
    rows=[(m-1-j,2*j,kk-j) for kk in range(k+1) for j in range(min(m-1,kk)+1)]
    f=[curvature(l) for kk,j,l in cols]
    return S.Matrix([[ff.get(ij,0) for ff in f] for ij in rows]),cols,rows

def diagonal(m,k):
    D=lambda f:2*b*f.diff(u)+v*f.diff(b)
    C=lambda f:4*b*f.diff(u).diff(v)+2*v*f.diff(b).diff(v)+2*u*f.diff(u).diff(b)+b*f.diff(b).diff(b)+2*f.diff(b)
    Lx=lambda f:4*u*f.diff(u).diff(u)+4*b*f.diff(u).diff(b)+v*f.diff(b).diff(b)+4*f.diff(u)
    Lz=lambda f:4*v*f.diff(v).diff(v)+4*b*f.diff(b).diff(v)+u*f.diff(b).diff(b)+4*f.diff(v)
    src=[u**(m-j)*b**(2*j)*v**(k-j) for j in range(min(m,k)+1)]
    dst=[(m-1-j,2*j,k-j) for j in range(min(m-1,k)+1)]
    vals=[D(C(f))/2-Lx(f)/2-D(D(Lz(f)))/4 for f in src]
    return S.Matrix([[f.get(ij,0) for f in vals] for ij in dst])

if __name__=='__main__':
    import sys
    for m in range(1,11):
        for k in range(21):
            a=diagonal(m,k)
            assert a.rows-a.rank()==int(1<=k<m)
    print('Diagonal rank pattern checked for m=1..10, k=0..20 (not a general theorem).',flush=True)
    for m in map(int,sys.argv[1:] or [2,3,4,5]):
        a,c,r=mat(m,m+1)
        for k in range(m+2):
            nr=sum(j[1]+2*j[2]<=2*k for j in r);nc=sum(kk<=k for kk,j,f in c);mat0=a[:nr,:nc]
            print('m',m,'k',k,'shape',mat0.shape,'cokernel',nr-mat0.rank(),flush=True)
        if m==4:
            assert a.shape==(18,20) and a.rank()==15
            print('Left null vectors:',a.T.nullspace())
