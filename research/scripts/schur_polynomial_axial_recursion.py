"""Exact polynomial recursion for K(r)=r/(1+r^2).

Run with an optional number of coefficients (default 12).
The main recursion uses only polynomial arithmetic over Q.
"""
from sympy.polys.rings import ring
from sympy import QQ
import sys
R,v=ring('v',QQ)
s=v-1
N=1

class S:
    """Truncated xi-series over Q[v]."""
    def __init__(self,a):
        if isinstance(a,S):
            self.a=a.a[:]
        elif isinstance(a,(list,tuple)):
            self.a=[R(x) for x in a[:N+1]]+[R.zero]*max(0,N+1-len(a))
        else:
            self.a=[R(a)]+[R.zero]*N
    def __add__(self,b):
        b=S(b)
        return S([a+c for a,c in zip(self.a,b.a)])
    __radd__=__add__
    def __neg__(self):
        return S([-a for a in self.a])
    def __sub__(self,b):
        return self+-S(b)
    def __rsub__(self,b):
        return S(b)+-self
    def __mul__(self,b):
        b=S(b)
        return S([sum((self.a[i]*b.a[j-i] for i in range(j+1)),R.zero)
                  for j in range(N+1)])
    __rmul__=__mul__
    def __truediv__(self,b):
        b=S(b)
        out=[]
        for j in range(N+1):
            c=self.a[j]-sum((b.a[i]*out[j-i] for i in range(1,j+1)),R.zero)
            out.append(c.exquo(b.a[0]))
        return S(out)
    def E(self):
        return S([i*a for i,a in enumerate(self.a)])
    def D(self):
        return S([v*a.diff(v)-4*i*a for i,a in enumerate(self.a)])
    def dx(self):
        return S([(i+1)*self.a[i+1] for i in range(N)]+[R.zero])

def calc(h):
    """Rescaled Ricci residual v²(Lambda*f-Ric/|y|²)."""
    x=S([0,1])
    f=1+h*v**2
    A=h.D()+2*h
    l=A*v**3-h.dx()
    T=f*v**2+(x*v**4-s)*l+2*x*s*((l.D()-2*l)*v**3-l.dx())
    Delta=f*T-x*s*v**2*l*l
    B=(f*(A*v**4*QQ(1,2)-h.dx()*v+s*(l.D()-2*l))
         -l*A*s*v**2*QQ(1,2))/Delta
    a=(A*QQ(1,2)-x*l*B)/f
    J=a*4*v**2-2*(B+B.E())+2*x*v**3*(B.D()-B)
    C=a*v**2-B-2*B.E()+2*x*v**3*(B.D()-B)
    Ric=(2*v**3*a+4*s*v**2*(a.D()+a)+4*v*(B+B.E())
         -v*J-2*s*(J.D()-J)
         +2*s*v**2*a*J+2*v**4*x*B*J+4*s*v**3*x*B*(J.D()-J)
         -4*s*B*J.E()-4*s*v**4*a*a-4*v**6*x*B*a
         -8*s*v**5*x*B*(a.D()+a)+8*s*v**2*B*a.E()+4*v**4*x*B*B
         -s*C*C-s*(a*v**2-B)*(a*v**2-B))
    lam=(16-4*v-x*4*v**4)/((1+x*v**3)*(1+x*v**3))
    return lam*f-Ric

def integ(p,shift,step):
    """Expand in s=v-1, divide coefficients by step*k+shift, return in v."""
    q=p.compose(v,v+1)
    q=R.from_dict({k:a/QQ(step*k[0]+shift) for k,a in q.items()})
    return q.compose(v,v-1)

def run(n):
    global N
    ps=[R.zero,-v-1]
    for j in range(2,n+1):
        N=j-1
        C=calc(S(ps)).a[N]
        assert C.get((0,),0)==0 and C.get((1,),0)==0
        A=C.get((2,),0)
        assert C.get((3,),0)==A/2
        Q=(C-v**2*A-v**3*A/2).exquo(v**4)
        pj=-integ(v*A/2+v**2*integ(Q,3,2),1,1)/QQ(2*j*j)
        assert pj.get((0,),0)==pj.get((1,),0)
        assert pj.degree()==3*j-2
        assert pj.get((3*j-2,),0)==(-1)**j
        assert pj.get((3*j-3,),0)==(-1)**j*j
        ps.append(pj)
        print(j,'degree',pj.degree(),'constant v=0',pj.get((0,),0),flush=True)
        if j<=3:
            print(pj,flush=True)
    N=n
    C=calc(S(ps))
    assert all(c==0 for c in C.a[:n])
    return ps

def arbitrary_profile_check():
    global N
    N=5
    h=S([0,-1-v,3+3*v+7*v*v+4*v**3,
         -5-5*v+v*v-2*v**3,1+v+5*v**4])
    for a in calc(h).a:
        assert a.get((0,),0)==0 and a.get((1,),0)==0
        assert a.get((3,),0)==a.get((2,),0)/2
    print('Arbitrary trial profile low-v identity passed.')

def reference_check():
    import sympy as sp
    x,e=sp.symbols('tau epsilon')
    f=1/(1+(1+e)*x)
    D=lambda z:-x*sp.diff(z,x)-e*sp.diff(z,e)
    l=D(f)-sp.diff(f,x)
    T=f+(x-1+e)*l+2*x*(1-e)*(D(l)-l-sp.diff(l,x))
    Delta=f*T-x*(1-e)*l*l
    n=f*(D(f)/2-sp.diff(f,x)+(1-e)*(D(l)-l))-(1-e)*l*D(f)/2
    assert sp.cancel(Delta-e**2*(x+1)*(-2*e*x+6*x*x+7*x+1)/(1+x+e*x)**4)==0
    assert sp.cancel(n-e**2*(-2*e*x+6*x*x+13*x+4)/(2*(1+x+e*x)**4))==0
    assert sp.cancel(f-(1-e)*l-e**2*(2*x+1)/(1+x+e*x)**2)==0
    print('Reference identities passed.')

if __name__=='__main__':
    run(int(sys.argv[1]) if len(sys.argv)>1 else 12)
    arbitrary_profile_check()
    reference_check()
