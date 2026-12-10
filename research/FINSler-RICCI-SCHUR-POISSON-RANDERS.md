# Critical Randers metrics with prescribed Einstein coefficient via the Poisson equation

10 December 2026. Follow-up to the author's uploaded three-page manuscript, "The Ricci–Schur lemma fails for conic Randers metrics." This is a new elementary unified family for the conic problem, independent of the separate full-slit analytic construction. It works in dimension five as well as all other dimensions, and gives arbitrary transverse Einstein coefficients locally in positive signature. No PW equation is imposed.

## 1. The exact curvature identity

Let (N,gamma) be an arbitrary pseudo-Riemannian manifold of dimension n-1, phi:N->(0,infinity) smooth, and M=R_t x N. At y=(a,w), a=dt(y), write Q=gamma(w,w), r=sqrt(a^2+phi Q), P=r+a. Define

    F=(r+a)/phi,       L=F^2

on the open conic domain r>0, P>0. Then

    Ric_F = Ric_gamma(w,w) + (1/2)(Delta_gamma phi) F^2.

Here Ric_gamma(w,w) is the quadratic Ricci contraction of the transverse metric and Delta_gamma=tr_gamma Hess_gamma, positive second-derivative convention. In particular F is Einstein (on the stated entire regular conic domain) if and only if gamma is Ricci-flat, and in that case its Einstein coefficient is exactly lambda=(1/2) Delta_gamma phi.

For the converse, at a>0,w=0 the identity forces lambda=(1/2) Delta_gamma phi. Every w can occur in an admissible direction by taking a sufficiently large positive value; hence Ric_gamma(w,w)=0 for all w.

The metric is a critical Randers metric: alpha=r/phi, beta=dt/phi, with background Randers metric phi^-2 dt^2+phi^-1 gamma and squared beta norm 1. To see regularity, use h=dt^2+phi gamma, ell=h(y,.)/r, m=ell+dt. Then g_L=(1/2)L_yy=phi^-2[m tensor m+(P/r)(h-ell tensor ell)]. The splitting into span(y) and ker(m) is g_L-orthogonal, since m(y)=P>0; projection along y identifies ker(m) with the h-orthogonal complement of y, and h-ell tensor ell is the pullback of that restricted form. Consequently g_L is nondegenerate of the same signature as h. If gamma is positive definite, the domain omits precisely the negative t-ray and g_L is positive definite on every other nonzero direction. L extends smoothly to the excluded ray but its fundamental tensor vanishes there. For indefinite gamma only the stated real, positive conic domain is claimed. Negative-definite signature is obtained by reversing L, which preserves the spray and reverses the coefficient in Ric=lambda L. No full-slit or regular null-cone assertion.

## 2. Short invariant proof

Use the half-spray convention xddot+2G=0, so that the manuscript's G is twice G here. Let G_0 be the product Levi-Civita spray of dt^2+gamma, E=partial_t, W=grad_gamma phi, b=d phi(w), c=d phi, and m_F=partial_y F.

The defining quadratic equation phi F^2-2a F-Q=0 gives

    phi F-a=r,
    m_F=(F dt+gamma(w,.))/r,
    delta^0 F=-F^2 c/(2r),

where delta^0 is the horizontal derivative for the product background.

Along canonical geodesics F is constant (autonomous 2-homogeneous regular Lagrangian), and the cyclic t Euler-Lagrange equation conserves partial_a L=2F^2/r; hence r is constant too. The transverse Euler-Lagrange equation, using partial_w L=2F gamma(w,.)/r, is precisely

    nabla^gamma_w w=-(F^2/2) W.

Differentiating a=phi F-r gives tddot=F b. Thus the exact canonical spray difference is

    D=G-G_0=-(F b/2) E+(F^2/4) W.

Its vertical derivative N_D is the rank-at-most-two endomorphism

    N_D=E tensor (-(b m_F+F c)/2)+W tensor (F m_F/2).

Since m_F(E)=F/r and m_F(W)=b/r, we have div_y D=tr N_D=0 identically. The rank-one trace identity gives

    tr(N_D^2)=-F^3 gamma(W,W)/(2r).

In product normal coordinates at any point, the base divergence is

    2 div_x D=(F^2/2) Delta_gamma phi-F^3 gamma(W,W)/(2r).

This follows directly by differentiating F^2 W/4 horizontally. Because G_0 and its vertical derivatives vanish at the point, and div_y D=0 identically, the exact difference of spray Ricci scalars is

    Ric_G-Ric_G0=2 div_x D-tr(N_D^2)=(F^2/2) Delta_gamma phi.

The background Ricci is Ric_gamma(w,w). The cancellation is independent of dimension and signature. This proves the claimed exact nonlinear identity; no assumption on phi other than positivity and smoothness.

## 3. Elementary examples and prescribed coefficients

For any n>=3 take gamma flat of the desired signature on the n-1 transverse coordinates, and a non-null coordinate v with gamma^vv=epsilon in {+1,-1}. Choosing phi=v^3 on v>0 gives

    F=[sqrt((y^t)^2+v^3 gamma(w,w))+y^t]/v^3,
    Ric_F=3 epsilon v F^2,   d lambda=3 epsilon dv.

This is a single explicit algebraic example in every dimension, with no exception at n=5. The Euclidean case excludes one ray per fiber; the indefinite cases use the regular cone. Alternatively phi=e^(2v) gives a positive-definite example on all R^n, lambda=2e^(2v); in other signatures lambda=2 epsilon e^(2v).

For any prescribed smooth function lambda(v), integrate phi''=2 epsilon lambda(v) and add a constant to make phi positive on a neighborhood. In positive signature, the local Poisson equation also permits any smooth prescribed lambda depending on all transverse coordinates, by solving Delta phi=2 lambda locally and adding a constant. In arbitrary mixed signature, the elementary one-coordinate construction suffices to realize arbitrary one-coordinate coefficients; no general ultrahyperbolic Cauchy solvability claim is needed.

## 4. The author's original theorem strengthens to harmonic conformal factors

On Euclidean R^3 with coordinates (t,v,x), set P=|y|+dt(y), F=e^(2u(v,x))P, allowing any smooth u independent of t. This is the above family with phi=e^(-2u) and gamma=e^(2u)(dv^2+dx^2), since phi gamma is the Euclidean transverse metric. In two dimensions gamma is Ricci-flat iff u is harmonic. The exact Ricci formula is

    Ric_F=2 |grad u|^2 P^2-2 |y| P Delta u.

Thus F is Einstein iff Delta u=0, and then

    lambda=2 e^(-4u)|grad u|^2.

All gradient/Laplacian symbols in these two equations refer to the Euclidean transverse plane. The original classification of u(v) as affine is the special case Delta u=u''. This can also be proved directly by the manuscript's trace computation: replace u' dv by du, u' V by grad u, u'^2 by |grad u|^2, and the base derivative term by -2 r P Delta u. Explicitly, in dimension n and for the flat positive-definite background with du(E)=0, the base term is (3-n) Hess u(y,y)-2rP Delta u, and the vertical term is (n-3)du(y)^2+[(8-2n)r+2a]P |grad u|^2; in dimension three the extra terms vanish. This supplies a minimal edit to the current proof if the author keeps the original presentation.

The old curved-product construction with its exceptional n=5 is valid but no longer necessary for the manuscript's all-dimension/signature remark. The new family has a particularly simple indicatrix: F=1 implies a=(phi-Q)/2, with the branch condition phi-a>0. In positive signature this is the entire paraboloid, whose quadratic part is independent of the base function phi in the fixed gamma coordinates.

## 5. Manuscript advice

Keep the original global three-dimensional example as a particularly elegant corollary; either add the unified Poisson family as a short proposition, or replace the main theorem with the unified identity and deduce the original theorem via the conformally flat transverse metric. The latter is a stronger result with a short direct proof. See ../manuscripts/ricci-schur-conic-revision-suggestions.md for ready-to-paste wording. Emphasize sharpness of the regularity hypothesis, not a contradiction to the classical regular Randers theorem. For terminology, the positive-definite condition ||beta||_alpha=1 is the threshold where the indicatrix becomes parabolic and the fundamental tensor first degenerates; indefinite signature uses the algebraic unit-norm relation and a regular cone, not global strong convexity.

Literature verified in this turn: Bao–Robles, Ricci and flag curvatures in Finsler geometry, 2004, Lemma 11, printed p. 242, https://library.slmath.org/books/Book50/files/06BR.pdf (opened and inspected the page); Tang–Yu, Some remarks on Einstein–Randers metrics, arXiv:1705.11111, Theorem 5.1, p. 8, https://arxiv.org/pdf/1705.11111 (opened and inspected the page). The latter explicitly assumes Ricci constant K; this does not assert constancy of an initially variable coefficient in the critical case. No exhaustive priority claim.

Verification actually executed in a local Python/SymPy container: exact rank-two trace cancellation, direct canonical half-spray equation at rational points and direct spray Ricci equality for phi=1+v+v^2, flat gamma in dimensions 3, 4 and 5, including a mixed-signature 3D case; all passed. Also checked the harmonic extension for u=v^2+vx-x^2 and u=v^2+x^2 by direct 3D calculation, and the earlier perpendicular/parallel trace formulas symbolically. The proofs above are independent of these finite tests. No Lean check or independent human review. Scope: conic critical Randers only; the proposed manuscript should remain separate from the full-slit existence manuscript.
