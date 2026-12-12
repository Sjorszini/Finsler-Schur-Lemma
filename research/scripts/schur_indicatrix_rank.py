"""Exact coefficient ranks for simple compact-indicatrix families.
The variable c is either a shape ratio or a longitudinal translation.
See FINSler-RICCI-SCHUR-COMPACT-INDICATRIX-EVOLUTION.md.
"""
import sympy as S
p,c,a,b,aa,bb,K,lam=S.symbols('p c a b aa bb K lam')
def test(label,M,values,pts):
    print(label,flush=True)
    Mp=S.diff(M,p);Mpp=S.diff(Mp,p)
    A=S.expand(M-p*Mp/2);B=S.expand(Mp**2/4-M*Mpp/2)
    Mt=a*M+b*S.diff(M,c);Mtp=S.diff(Mt,p)
    Z=S.cancel((M*(p*Mtp-Mt)/2-p*Mp*Mt/4)/B)
    def W(f):
        return p*(b*S.diff(f,c)+aa*S.diff(f,a)+bb*S.diff(f,b))+Z*S.diff(f,p)
    def logW(f):return S.cancel(W(f)/f)
    L1=S.cancel(Z/p+(logW(B)-logW(M)-logW(A))/2)
    L2=S.cancel((logW(A)-logW(M))/2)
    f=-W(L1)-L1**2-W(L2)-L2**2+K*M-lam
    coefs=[aa,bb,a*a,a*b,b*b,K,lam]
    for cv in values:
        rows=[]
        for pt in pts:
            expr=S.Poly(S.cancel(f.subs({p:pt,c:cv})),aa,bb,a,b,K,lam)
            rows.append([expr.coeff_monomial(v) for v in coefs])
        mat=S.Matrix(rows)
        assert mat.rank()==7 and mat[:,[0,1,2,3,4,6]].rank()==6
        print('shape',cv,'rank 7, flat rank 6; independent rows',mat.T.rref()[1],flush=True)

if __name__=='__main__':
    pts=[S.Rational(i,11) for i in [1,2,3,4,5,6,7,8,9,-2,-5]]
    test('odd variation',(1-p*p)*(1+c*p),[S.Rational(1,5)],pts)
    test('even variation',(1-p*p)*(1+c*p*p),[S.Rational(1,5)],pts)
    test('shifted fixed shape',(1-(p-c)**2)*(1+(p-c)**2/5),
         [S.S(0),S.Rational(1,7)],
         [S.Rational(i,8) for i in [1,2,3,4,5,6,-1,-2,-3,-4,-5,-6]])
