"""Exact modular rank certificates for rational and two-radical dual energies.
Python 3, SymPy, NumPy. Modulo a prime, not floating-point linear algebra.
The radical calculation uses both conjugate branches; see accompanying note.
"""
import sympy as S
import numpy as np
import random
from itertools import combinations_with_replacement, product
p=S.symbols('p:3')
n=3
pairs=list(combinations_with_replacement(range(n),2))
r2=sum(x*x for x in p)
mod=1000000007

def mat(a):
    return np.array(a,dtype=object)%mod
def inv(a):
    z=np.concatenate((a.copy(),np.eye(len(a),dtype=int).astype(object)),axis=1)
    for i in range(len(a)):
        k=next((k for k in range(i,len(a)) if z[k,i]%mod),None)
        if k is None: raise ZeroDivisionError('singular')
        z[[i,k]]=z[[k,i]]
        z[i]=z[i]*pow(int(z[i,i]),-1,mod)%mod
        for k in range(len(a)):
            if k!=i: z[k]=(z[k]-z[k,i]*z[i])%mod
    return z[:,len(a):]
def tr(a):return np.trace(a)%mod
def cv(x):return int(x.p)*pow(int(x.q),-1,mod)%mod

def row(Hs,vals,pt,cache,deriv=None):
    """Coefficient row in Hessian entries, gradient products, lambda."""
    z=dict(zip(p,map(S.Rational,pt)))
    def d(a,*inds):
        if deriv is not None:return deriv(a,*inds)
        k=(a,tuple(sorted(inds)))
        if k not in cache:
            cache[k]=S.diff(Hs[a],*[p[i] for i in k[1]]) if inds else Hs[a]
        return cv(cache[k].subs(z))
    l=len(Hs); m=l*n
    hs=[d(a) for a in range(l)]
    Ys=[mat([d(a,i) for i in range(n)]) for a in range(l)]
    Js=[mat([[d(a,i,j) for j in range(n)] for i in range(n)]) for a in range(l)]
    Ts=[[mat([[d(a,i,j,k) for j in range(n)] for i in range(n)]) for k in range(n)] for a in range(l)]
    Fs=[[[mat([[d(a,i,j,k,h) for j in range(n)] for i in range(n)]) for h in range(n)] for k in range(n)] for a in range(l)]
    H=sum(c*h for c,h in zip(vals,hs))%mod
    Y=sum(c*y for c,y in zip(vals,Ys))%mod
    J=sum(c*j for c,j in zip(vals,Js))%mod
    g=inv(J)
    T=[sum(vals[a]*Ts[a][k] for a in range(l))%mod for k in range(n)]
    F=[[sum(vals[a]*Fs[a][k][h] for a in range(l))%mod for h in range(n)] for k in range(n)]
    ix=list(product(range(l),range(n))); half=pow(2,-1,mod)
    ss=[]; ds=[]; nmat=[]; traces=[]; dtrp=[]; dtrA=[]; dsA=[]
    for a,i in ix:
        V=J[:,i]*hs[a]-Y[i]*Ys[a]; ss.append(V%mod)
        M=mat(np.column_stack([T[k][:,i]*hs[a]+J[:,i]*Ys[a][k]-J[i,k]*Ys[a]-Y[i]*Js[a][:,k] for k in range(n)]))
        ds.append(M); N=M@g*half%mod;nmat.append(N);traces.append(tr(N))
        Tp=[]
        for h in range(n):
            DM=mat(np.column_stack([F[k][h][:,i]*hs[a]+T[k][:,i]*Ys[a][h]+T[h][:,i]*Ys[a][k]+J[:,i]*Js[a][k,h]-T[h][i,k]*Ys[a]-J[i,k]*Js[a][:,h]-J[i,h]*Js[a][:,k]-Y[i]*Ts[a][h][:,k] for k in range(n)]))
            Tp.append(tr((DM@g-M@g@T[h]@g)*half))
        dtrp.append(mat(Tp))
        TA=[]; SA=[]
        for b in range(l):
            SA.append((Js[b][:,i]*hs[a]-Ys[b][i]*Ys[a])%mod)
            DM=mat(np.column_stack([Ts[b][k][:,i]*hs[a]+Js[b][:,i]*Ys[a][k]-Js[b][i,k]*Ys[a]-Ys[b][i]*Js[a][:,k] for k in range(n)]))
            TA.append(tr((DM@g-M@g@Js[b]@g)*half))
        dtrA.append(TA);dsA.append(SA)
    lin=[]
    for a in range(l):
        for i,j in pairs:
            v=ss[a*n+j][i]-Y[i]*traces[a*n+j]
            if i!=j:v+=ss[a*n+i][j]-Y[j]*traces[a*n+i]
            lin.append(v%mod)
    Q=mat([[dsA[b][a//n][i]-(ds[b]@g@Ys[a//n])[i]-Y[i]*dtrA[b][a//n]+hs[a//n]*dtrp[b][i]-tr(nmat[a]@nmat[b]) for b in range(m)] for a,i in [(j,j%n) for j in range(m)]])
    return mat(lin+[Q[i,j]+(Q[j,i] if i!=j else 0) for i,j in combinations_with_replacement(range(m),2)]+[-2*H])

def rref(rows):
    a=mat(rows);i=0;piv=[]
    for j in range(a.shape[1]):
        k=next((k for k in range(i,len(a)) if a[k,j]),None)
        if k is None:continue
        a[[i,k]]=a[[k,i]];a[i]=a[i]*pow(int(a[i,j]),-1,mod)%mod
        for k in range(len(a)):
            if k!=i:a[k]=(a[k]-a[k,j]*a[i])%mod
        piv.append(j);i+=1
        if i==len(a):break
    return a,piv

basepairs=list(combinations_with_replacement(range(6),2))
oldpairs=list(combinations_with_replacement(range(9),2))

def radical_sample(Q2,coef,pt,cache):
    z=dict(zip(p,map(S.Rational,pt))); Q=r2*Q2
    val=int(Q.subs(z))%mod
    if not val or pow(val,(mod-1)//2,mod)!=1:return []
    chi=pow(val,(mod+1)//4,mod)
    def rder(k):
        if k not in cache:
            if not k:cache[k]=S.S(1)
            else:
                R=rder(k[:-1]);i=k[-1]
                cache[k]=S.cancel(S.diff(R,p[i])+R*S.diff(Q,p[i])/(2*Q))
        return cache[k]
    result=[]
    for sign in [1,-1]:
        def deriv(a,*inds):
            k=tuple(sorted(inds))
            if a==1:return cv(rder(k).subs(z))*sign*chi%mod
            key=(a,k)
            if key not in cache:
                h=(r2 if a==0 else Q2)/2
                cache[key]=S.diff(h,*[p[i] for i in k]) if k else h
            return cv(cache[key].subs(z))
        try:r=row([None]*3,[1,coef,coef*coef%mod],pt,cache,deriv)
        except ZeroDivisionError:continue
        # Chain rule c=(A²,AB,B²), at A=1 and B=coef.
        J=mat([[2,0],[coef,1],[0,2*coef]])
        K=[mat([[2,0],[0,0]]),mat([[0,1],[1,0]]),mat([[0,0],[0,2]])]
        lin=mat(np.zeros(12,dtype=int));quad=mat(np.zeros(21,dtype=int))
        for c in range(3):
            for k,(i,j) in enumerate(pairs):
                v=r[6*c+k]
                for a in range(2):
                    lin[6*a+k]=(lin[6*a+k]+v*J[c,a])%mod
                    for b in range(2):
                        ij=tuple(sorted((3*a+i,3*b+j))); l=basepairs.index(ij)
                        quad[l]=(quad[l]+v*K[c][a,b])%mod
        for k,(i,j) in enumerate(oldpairs):
            v=r[18+k];c,ii=divmod(i,3);d,jj=divmod(j,3)
            for a in range(2):
                for b in range(2):
                    ij=tuple(sorted((3*a+ii,3*b+jj)));l=basepairs.index(ij)
                    quad[l]=(quad[l]+v*J[c,a]*J[d,b])%mod
        result.append(mat(list(lin)+list(quad)+[r[-1]]))
    return result

def certificate(rows,expected):
    a,piv=rref(rows)
    assert len(piv)==expected
    print('rank',len(piv),'of',len(rows),'sample rows',flush=True)
    if expected==33:
        f=next(j for j in range(34) if j not in piv)
        v=[0]*34;v[f]=1
        for i,j in enumerate(piv):v[j]=-a[i,f]%mod
        assert [(i,x) for i,x in enumerate(v) if x]==[(22,mod-1),(25,1)]
        Q=mat([[v[12+basepairs.index(tuple(sorted((i,j))))] for j in range(6)] for i in range(6)])
        assert len(rref(Q)[1])==4
        assert (Q[1,1]*Q[5,5]-Q[1,5]**2)%mod==mod-1
        print('Rank-four gradient block; principal minor (1,5) = -1.',flush=True)

if __name__=='__main__':
    rng=random.Random(18)
    pts=[(1,0,0),(0,1,0),(0,0,1)]
    pts+= [tuple(rng.randint(-6,6) for _ in range(3)) for _ in range(100)]
    pts=[pt for pt in pts if any(pt)]
    for name,Q,expected in [('rational axis',p[0]**4,33),('rational triaxial',p[0]**4+2*p[1]**4+3*p[2]**4,34),('rational mixed',p[0]**2*p[1]**2,34)]:
        print(name,flush=True);rows=[];cache={}
        for pt in pts:
            try:rows.append(row([r2/2,Q/(2*r2)],[1,pow(10,-1,mod)],pt,cache))
            except ZeroDivisionError:continue
            if len(rows)>=expected and len(rref(rows)[1])>=expected:break
        certificate(rows,expected)
    for name,Q2,expected in [('two radicals axis',2*p[0]**2+p[1]**2+p[2]**2,33),('two radicals triaxial',2*p[0]**2+3*p[1]**2+5*p[2]**2,34)]:
        print(name,flush=True);rows=[];cache={}
        for pt in pts:
            rows+=radical_sample(Q2,pow(3,-1,mod),pt,cache)
            if len(rows)>=expected and len(rref(rows)[1])>=expected:break
        certificate(rows,expected)
