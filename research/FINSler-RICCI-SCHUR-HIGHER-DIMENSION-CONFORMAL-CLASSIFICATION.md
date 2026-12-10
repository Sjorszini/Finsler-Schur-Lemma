# Flat critical Randers conformal classification in higher dimension

Follow-up to the three-dimensional classification and the conic Randers manuscript. A simple additional explicit family retains the flat Euclidean background: for x=(t,z), z in R^(n-1) minus 0,
    F=(|y|+y^t)/|z|^4,
    Ric_F=2(7-n)|z|^6 F².
This is a nonconstant-coefficient example in all n>=3 except n=7. It is Ricci-flat in n=7. The unified Poisson family in the earlier note works also in n=7, and in arbitrary signature. The present classification is only Euclidean, conic, and for this normalized conformal class. No claim about general full-slit metrics.

## Exact classification

On a connected product of an interval I and a connected open subset U of R^(n-1), n>=4, let F=exp(2u)(|y|+y^t) with smooth u(t,z). In dimensions n!=5 the Einstein condition holds exactly for the following conformal factors, wherever defined:
- exp(-2u)=At+B>0, with lambda=-(n-1)A²/4 (includes constant u);
- exp(-u)=C|z-z0|²>0 with C>0, with lambda=2(7-n)C^4|z-z0|^6.

In dimension 5 the Einstein condition is equivalent to u=U0(t)+V(z), where U0 is arbitrary smooth, and V is constant or exp(-V)=C|z-z0|² (C>0). The coefficient is lambda=exp(-4u)(|grad V|²-2U0''). The constant V can be absorbed into U0.

In particular, no nonconstant Einstein coefficient is possible within this normalized Euclidean conformal class in dimension seven, but this is not a general conic Schur theorem. In dimension three the prior classification applies (transverse harmonic u or exp(-2u)=At+B). For indefinite signature use the earlier unified Poisson family rather than claiming this classification as written.

## Proof

Use the half-spray convention and notation of the 3D classification note. Set m=n-3>0, E=partial_t, a=y^t, r=|y|, P=r+a, W=grad u, b=du(y), c=u_t, h=|W|², H=Hess u, d=grad_z u and D=Delta u. The exact arbitrary-dimensional formula from that note is
    Ric=2P(P h-2c b-r D)
          +m[(b+r c)²-2h rP-H(y,y)-r H(E,y)].
Set K=lambda exp(4u). Separating the even quadratic and odd (r times linear) parts of Ric-KP²=0 gives
    m H(y,y)=A r²+(2h-K)a²-4c a b+m b²,
    m H(E,y)=[(4-2m)h-2D-2K]a+(2m-4)c b,
    A=2(1-m)h-2D+m c²-K.
The comparison is legitimate on the open dense domain where y and -y are both admissible, extending to all directions by continuity of these expressions. Comparing the mixed t,z entries gives (m-2)c d=0.

If m!=2 and c!=0 on an open set, d=0 there. The transverse diagonal and longitudinal equations then give K=(2-m)c²-2c_t and K=-(m+2)c_t/2, hence c_t=2c² and dc=2c²dt. This identity extends to the whole connected domain by continuity and on the interior of the zero set. ODE uniqueness along paths implies either c nowhere zero, giving the longitudinal family exp(-2u)=At+B, or c identically zero.

In the latter case the longitudinal equation gives K=(2-m)h-D; then A=-mh-D. Tracing the transverse equation gives D= -m h/2. It follows that
    Hess_z u=du tensor du - |grad_z u|² Id/2,   K=(2-m/2)h.
Set f=exp(-u)>0. Then Hess f=|grad f|² Id/(2f). In transverse dimension >=2 a scalar Hessian Hess f=k(z) Id has constant k, by equality of mixed third derivatives. Hence f=C|z|²+B dot z+E0 and |grad f|²=4C f. If C=0, B=0 and f is constant. Otherwise positivity gives C>0, and completing the square gives f=C|z-z0|². Substitution yields the stated coefficient 2(7-n)C^4|z-z0|^6. Conversely these equations imply the exact Ricci identity in every direction.

If m=2 (n=5), the mixed equation instead gives H(E,z)=0 identically, hence u=U0(t)+V(z) on the connected product. From the longitudinal equation Htt=-D-K and tracing the transverse equation gives K=-2D-|d|², A=-|d|². Thus Hess V=d tensor d-|d|² Id/2, the same equation solved above; no restriction remains on U0. Since Delta V=-|d|², the coefficient is K=|d|²-2U0''. Converse follows by substituting back into the two polynomial identities.

## Manuscript suggestion

If retaining the original three-dimensional theorem, a short optional remark is: "The same flat conformal ansatz also gives a higher-dimensional family. On R x (R^(n-1) minus 0), the metric F=(|y|+y^t)/|z|^4 has Ric=2(7-n)|z|^6 F². The dimension-seven exception is avoided by the more general Poisson construction." For brevity, the Poisson formula remains the most uniform all-dimension/signature remark. The new classification can be reserved for a longer version; the original u=v example is still simpler in 3D.

## Verification in this turn

Actually ran a local SymPy computation of the rank-one trace formula for arbitrary dimension, obtaining zero symbolic residual. Also ran direct spray Ricci differentiation at rational points in dimensions 4,5,6,7,8 for u=-log|z|², u=-log(t)/2, and the mixed 5D profile u=t²-log|z|². Every assertion passed. The direct checks use the canonical spray formula from the preceding proof, not an independent inversion of the fundamental tensor; the classification proof uses exact algebra, not the finite checks. No independent human review, Lean check, new literature search, or original PDF upload in this turn.
