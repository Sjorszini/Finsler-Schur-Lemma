# Choosing axial data and a projective obstruction at a regular spherical center

12 December 2026. Two follow-ups to the full-slit construction: choose an elementary radial Jacobi field rather than prescribe lambda; and test projective deformation of a spherical Riemannian background. The first produces a different exact metric (using the established analytic existence proof), with rational angular coefficients through order five. The second gives an exact obstruction, independent of any convergence theorem. Neither produces a new finite closed form or shorter independent convergence proof.

## 1. A better axial choice for the convergent counterexample

Use the normalized spherical profile L=|y|² f(w,s), f=1+sum_(j>=1) w^j b_j(s), s=(x.y)²/|y|², w=|x|²-s. In dimension three the radial transverse Jacobi length is K(r)=r sqrt(M(r²)), M(s)=1+s b1(s). The Einstein coefficient follows from K by lambda(r)=-2 K''(r)/K(r).

Choose K(r)=r/(1+r²). Then

    M(s)=(1+s)^(-2),
    b1=-(s+2)/(1+s)^2,
    Lambda(u)=4(3-u)/(1+u)^2.

In particular Lambda(0)=12 and Lambda'(0)=-28. The general analytic spherical existence theorem (FULL-SLIT-EXISTENCE.md) and its elementary majorant reformulation apply to this analytic source; its unique normalized solution has exactly this b1 by the axial Jacobi equation. The metric is positive, reversible and strongly convex on a sufficiently small common ball for all nonzero velocities. No finite truncation is claimed Einstein.

Apply the exact two-quadrature recursion of FULL-SLIT-QUADRATURES.md:

    d_j=2j,  f_<j=1+sum_(i<j) w^i b_i,
    F_j=[w^(j-1)](Lambda(w+s) f_<j-R(f_<j)),
    (r³ beta_j(r²)/M(r²)^(2j-3))_r
          = r² F_j(r²)/(d_j M(r²)^(2j-3)),
    b_j=-M^(2j-1)/(j s) integral_0^s beta_j(v)/M(v)^(2j-2) dv.

For this M the coefficients are rational at least through j=5. The first two after b1 are

    b2=(72s^4+432s^3+865s²+732s+237)/(72(1+s)^6),

    b3=-(23328s^7+233280s^6+910754s^5+1883496s^4
         +2287317s³+1653048s²+658368s+107568)/(23328(1+s)^10).

Exact truncated rational arithmetic and rational integration gave the following denominators (reduced over Q[s], with integer normalization):

    j=1: (1+s)^2
    j=2: 72(1+s)^6
    j=3: 23328(1+s)^10
    j=4: 287400960(1+s)^14
    j=5: 514476458496000(1+s)^18.

For j=2,...,5 the first integrand is a polynomial in r plus a rational part with denominator (1+r²)^2; the residue at i vanishes (hence also at -i). Its primitive is rational. The second integrand is a polynomial in s. The computation of j=6 did not finish within the execution budget, and no assertion about that coefficient is made. The calculation uses exact coefficients, not numerical quadrature. Conjectural pattern: b_j=M^(2j-1) P_j(s), P_j polynomial. If proved, the change xi=w/(1+s)^4 could be useful for the convergence proof: f=1+(1+s)^2 sum P_j(s) xi^j. At present there is no all-order structural proof or new majorant estimate. The rationality of the first five coefficients is not a claim that the full profile is rational in the angular variable; that would contradict the previously established spherical rational obstruction.

A separate scan M=(1+s)^m for integers -8<=m<=8, m!=0, found that the first primitive for b2 is rational for all tested negative m, and has nonzero residue at i for all tested positive m. For m=-2,-3,-4,-5 both primitives for b3 were rational. The previously studied m=-1 has nonzero residue in the b3 first primitive. The choice m=-2 is the smallest tested negative magnitude improving that earlier result.

## 2. Projective reconstruction from angular momentum

**Proposition.** Let F be a reversible real analytic full-slit strongly convex spherical Finsler metric on a ball in dimension three, including its center. Suppose its unparametrized geodesics are those of a real analytic spherical Riemannian metric g regular at the same center. If Ric_F=lambda(x) F², then F is Riemannian on a neighborhood of the center and lambda is constant there. This is a local centered result, not a theorem about nonspherical projective deformations, conic metrics, or arbitrary annuli. It does not impose lambda in advance.

Proof. Write g=dt²+a(t)² dOmega² in radial arclength, a(0)=0, a'(0)=1, and a odd analytic at 0. Restrict to a small ball on which a'>0. Let z=|angular velocity|/y^t on the outgoing patch y^t>0. Write F=y^t f(t,z). For g the conserved unit angular momentum is

    j=a² z/sqrt(1+a² z²).

For F the conserved unit angular momentum is p=f_z. Projective equivalence means they are conserved on the same oriented paths (the momenta of the length functionals are zero-homogeneous). In particular there is a single function p=psi(j): for fixed j the outgoing geodesics traverse the radial interval a(t)>j, so p(t,j) is constant there. Fix an interior reference radius to see that psi is analytic and odd near j=0, using reflection symmetry and strong convexity; psi'(0)>0. Shrink the ball so every j used is in this interval. A constant scaling of F normalizes psi'(0)=1. Reversibility together with transverse O(2) invariance implies F is even in radial velocity, so E=f-zp tends to zero at the turning direction. Since E_p=-z, integration gives

    E(t,psi(j))=integral_j^a psi'(v) v/[a sqrt(a²-v²)] dv.

This reconstructs F entirely from g and psi. In particular with x=j²/a², u=a², and D=F/F_g,

    D=sqrt(1-x) E + sqrt(x) psi(a sqrt(x))/a.

If psi(j)=sum_(m>=0) c_m j^(2m+1), c0=1, then

    D=sum_(m>=0) c_m u^m P_m(x),
    P_m=(2m+1) sum_(l=0)^m (-1)^l binom(m,l)
                         (1-x)^(l+1)/(2l+1)+x^(m+1).

The expansion converges for sufficiently small a and all x in [0,1] by analyticity of psi and the integrable kernel. For verification P_m obeys P_m+2(1-x)P_m'=x^m and has degree m; in particular

    P0=1,
    P1=2-x,
    P2=(8-4x-x²)/3,
    P3=(16-8x-2x²-x³)/5,
    P4=(128-64x-16x²-8x³-5x^4)/35.

## 3. Remove the first (Riemannian) projective deformation

There is a family of Riemannian metrics with exactly the same paths,

    g_kappa=dt²/(1+kappa a²)^2+a²/(1+kappa a²) dOmega².

Indeed its angular momentum is j_kappa=j/sqrt(1+kappa j²), an invertible function of j on a small ball, and angular great-circle paths and slope laws are therefore unchanged. The radial rays and turning directions follow by continuity. Equivalently this can be checked directly from the warped Christoffel symbols. It is analytic and regular at the center. In its own radial arclength and angular radius it is again a spherical warped metric. Substituting j=j_kappa+kappa j_kappa³/2+... into psi shows that taking kappa=-2 c1 makes the new c1=0. Thus there is no loss in assuming

    psi(j)=j+b j^5+c3 j^7+c4 j^9+...,
    D=1+b u² P2+c3 u³ P3+c4 u^4 P4+....

## 4. Einstein equation with lambda free

Use the thesis spray convention G=G_g+2 P y. On a g-unit geodesic P=(log D)_dot/2 and the Ricci transformation is

    Ric_F=Ric_g+2(P²-P_dot)
         =Ric_g+3/2 (D_dot/D)²-D_ddot/D.

The derivative is along the g-affine geodesic; lambda F² evaluated there equals Lambda(u) D². This is the standard projective Ricci formula (see also Shen, On Projectively Related Einstein Metrics, arXiv:math/9910100); it follows by substituting the projective spray change in the trace-curvature formula.

Write A(u)=a'(t)²=1+K u+A2 u²+A3 u³+..., analytic since a is odd and has nonzero derivative at zero. Let Eop=u partial_u-x partial_x, the derivative at fixed j times u. Then

    Ric_g=-(2-x) A_u+x(1-A)/u,
    D_dot²=4 A(1-x)(Eop D)²/u,
    D_ddot=2 A(1-x)(2 Eop-1) Eop D/u
             +2[(1-x) A_u+A x/u] Eop D.

For example, the radial and tangential Ricci eigenvalues are -2 a''/a and (1-a'^2-aa'')/a². The g-unit radial velocity squared is 1-x, giving the first formula; applying d/dt along the geodesic gives the others. Multiply the Einstein equation by D² to obtain the entirely polynomial-coefficient identity

    0=Ric_g D²+6 A(1-x)(Eop D)²/u-D D_ddot-Lambda D^4.       (*)

We have not prescribed Lambda: all its Taylor coefficients are independent unknowns.

At order u^0 the identity gives Lambda0=-2K. At order u^1, comparing the constant and linear terms in x gives A2=-24b and Lambda1=64b. At order u² the x², x and constant terms give c3=-K b/3, A3=0, Lambda2=0.

At order u³, writing a=A4, c=c4 and l=Lambda3, the residual in (*) is exactly

    x³ (8 K² b/15 - 8 b²/3 -16c/5)
    +x² (32 K² b/5 +288 b² -192c/5)
    +x (-192 K² b/5+3a-1408 b²+1152c/5)
    +512 K² b/15-8a+3584 b²/3-1024c/5-l.

The x³ equation forces c=K² b/6-5 b²/6. The x² coefficient is then 320 b². Hence b=0. This forces A2, A3, c3, c4 and Lambda1, Lambda2 to vanish, and the same order forces A4=Lambda3=0.

For the all-order argument, suppose the first nonzero remaining c_m has m>=3. Below order u^(m-1) the metric F agrees with g to the relevant orders, so the Einstein identity forces A2,...,A_(m-1)=0 and Lambda1,...,Lambda_(m-2)=0 (the x coefficient at each order is (j-1) A_j). At order u^(m-1) the new c_m contributes

    -2 c_m [(1-x)(2 E_m-1) E_m P_m+x E_m P_m],
    E_m=m-x partial_x.

This polynomial has degree m-1 and nonzero leading coefficient. In fact if P_m=sum p_k x^k, then p_m=-1/(2m-1), p_(m-1)=2m p_m/(2m-3), p_(m-2)=2(m-1) p_(m-1)/(2m-5), by the recurrence from section 2. Its x^(m-1) coefficient is -2 c_m(p_(m-1)-4p_(m-2)), which cannot vanish for c_m!=0. At this order Ric_g and the new Lambda have degree at most one in x, so no cancellation is possible. This contradiction proves that all c_m>=2 vanish. Analyticity gives psi(j)=j, D=1. Thus F=g in the adjusted projective gauge, up to the initial constant normalization. Ordinary Riemannian Schur yields constant lambda. QED.

The finite coefficient calculations were actually executed in a rational polynomial ring in u,x. The all-order conclusion is analytic and uses the displayed exact coefficient recurrence, not a finite jet inference. The known spherical full-slit counterexample therefore cannot be projectively related to a centered spherical Riemannian metric in this reversible analytic class.

## 5. Context and next steps

Locally projectively flat regular Finsler metrics have scalar flag curvature, and the Einstein condition then implies isotropic flag curvature; the usual Finsler flag-curvature Schur lemma in n>=3 forces its constancy. Projective deformation of Euclidean or constant sectional curvature backgrounds cannot work. The proposition above excludes a considerably larger specific curved projective class without requiring its background g to be Einstein. No assertion is made for nonspherical projective deformations of general Riemannian or Finsler backgrounds, for nonreversible metrics, or for smooth nonanalytic profiles. The search did not include a full priority review. References consulted in search results: Shen, arXiv:math/9910100; Projective Einstein Finsler metrics, https://www.kurims.kyoto-u.ac.jp/EMIS/journals/AMAPN/vol24_1/amapn24_12.pdf (not relied upon for the new obstruction).

The axial data choice is more promising for simplification than further centered spherical Riemannian projective deformations. The next precise question is whether the rescaled coefficients P_j above are polynomial at every order and whether a simple convergence estimate follows in xi,s. No new proof of that conjecture, independent expert review, or formal verification is claimed.
