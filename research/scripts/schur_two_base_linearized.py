"""Exact two-base linearized Einstein construction at a resonant Minkowski norm.
Uses Heefer's full spray. Requires SymPy only.
The rational-field calculation proves an identity for all directions, not samples.
"""
import sympy as s
from sympy.polys.fields import field
from sympy import QQ
K,t=field('t',QQ);v=1-t;c=t
P=c*c+2*c*v+v*v/2;Pv=2*c+v;Pc=2*c+2*v
# Inverse fundamental tensor divided by L0, at r²=1.
a0=2/(2*c+v)
den=4*c**4+10*c**3*v+8*c*c*v*v+5*c*v**3+v**4
b0=(8*c**3+8*c*c*v)/((2*c+v)*den)
c0=-4*c*v/den
d0=(4*c**3+6*c*c*v+6*c*v*v+v**3)/den
class Lin:
    # Linear differential expression in the 9 jets of A,B,C.
    def __init__(self,l):self.l=l
    def __add__(self,g):return Lin([a+b for a,b in zip(self.l,g.l)])
    def __neg__(self):return Lin([-a for a in self.l])
    def __sub__(self,g):return self+-g
    def __mul__(self,r):return Lin([a*r for a in self.l])
    __rmul__=__mul__
    def __truediv__(self,r):return self*(1/K(r))
    def diff(self):
        out=[a.diff(t) for a in self.l]
        for i,a in enumerate(self.l):
            if i%3!=2:out[i+1]+=a
            else:assert not a
        return Lin(out)
A,B,C=[Lin([K.one if i==3*j else K.zero for i in range(9)]) for j in range(3)]
# At r²=1, partial_v of (r²)^d f(t) is d f-t f'.
vd=lambda f,d:f*d-f.diff()*t
cd=lambda f,d:f*d+f.diff()*(1-t)
pv=lambda f,d:vd(f,d)+f*(Pv/(2*P))
pc=lambda f,d:cd(f,d)+f*(Pc/(2*P))
# X=u X1+b² X2, Y=u b Y1+b³ Y2, Z=u b Z1+b³ Z2.
X1=B*(2*v)-A*4;X2=B*2+C*(12*v)
Y1=vd(A,1)*8+vd(B,0)*(4*v);Y2=vd(B,0)*4+vd(C,-1)*(8*v)
Z1=cd(A,1)*8+cd(B,0)*(4*v);Z2=cd(B,0)*4+cd(C,-1)*(8*v)
x1=X1*a0/2;x2=X2*a0/2
y1=(Y1*a0+(X1+Y1*v)*b0+Z1*(c0*c))/2
y2=(Y2*a0+(X2+Y2*v)*b0+Z2*(c0*c))/2
z1=((X1+Y1*v)*c0+Z1*d0)/2;z2=((X2+Y2*v)*c0+Z2*d0)/2
# div_y delta G/L0=u b D1+b³ D2.
D1=x2*2+pv(x1,0)*2+y1*3+pv(y1,-1)*(2*v)+z1+pc(z1,-1)*(2*c)
D2=pv(x2,-1)*2+y2*5+pv(y2,-2)*(2*v)+z2+pc(z2,-2)*(2*c)
R1=x1*4+y1*v-D1*v/2;R2=x2*4+y1*2+y2*(3*v)-D1-D2*(3*v)/2
rows=[R1.l,R2.l]
def solve(N):
    basis=[(j,k,t**k) for j in range(3) for k in range(N-j+1)]
    mat=[];rhs=[]
    for i,row in enumerate(rows):
        fs=[]
        for j,k,f in basis:
            ds=[f,f.diff(t),f.diff(t).diff(t)]
            fs.append(sum((row[3*j+l]*ds[l] for l in range(3)),K.zero))
        den=K.ring.one
        for f in fs:den=den.lcm(f.denom)
        pp=[f.numer*den.exquo(f.denom) for f in fs]
        target=den if i==0 else K.ring.zero
        for k in range(max([p.degree() for p in pp]+[target.degree()])+1):
            mat.append([p.get((k,),QQ.zero) for p in pp])
            rhs.append(target.get((k,),QQ.zero))
    M=s.polys.matrices.DomainMatrix.from_list(mat,QQ)
    V=s.polys.matrices.DomainMatrix.from_list([[i] for i in rhs],QQ)
    r=M.rank();r2=M.hstack(V).rank()
    print('degree',N,'columns',len(basis),'rank',r,'augmented rank',r2,flush=True)
    if r!=r2:return None
    assert r==len(basis)
    sol=M.to_Matrix().gauss_jordan_solve(V.to_Matrix())[0]
    fs=[K.zero]*3
    for (j,k,f),a in zip(basis,sol):fs[j]+=K(a)*f
    for i,row in enumerate(rows):
        assert sum((row[3*j+l]*g for j,f in enumerate(fs) for l,g in enumerate([f,f.diff(t),f.diff(t).diff(t)])),K.zero)==int(i==0)
    return fs
if __name__=='__main__':
    tt=s.Symbol('t')
    assert [s.cancel(a.as_expr()).subs(tt,1) for a in rows[0]]==[-8,0,0,0,0,0,0,0,0]
    assert all(s.cancel(a.as_expr()).subs(tt,1)==0 for a in rows[1])
    assert solve(10) is None and solve(11) is None
    fs=solve(12)
    assert fs is not None
    assert fs[0].as_expr().subs(tt,1)==-s.Rational(1,8)
    for name,f in zip('ABC',fs):print(name,'=',f)
    print('Exact identities R1=1, R2=0: delta Ric/L0=|x_perp|² for every direction.')
