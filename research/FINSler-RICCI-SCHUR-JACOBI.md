# Geometric verification of the full-slit construction

12 December 2026. Companion to [the elementary proof](../manuscripts/ricci-schur-elementary.tex). The calculation below obtains the curvature from lengths of rotational Jacobi fields. It does not differentiate the spherical spray to obtain curvature. The two formulas agree for arbitrary profiles. The final section checks the first nonzero term of the averaged Schur identity separately.

## Convergence shortcut

In the paper the formal inequality is Z ≼ t Q(t,Z) with Q a finite polynomial with nonnegative coefficients. For C at least the largest coefficient of Q, the geometric series gives Q(t,Y) ≼ C/(1-t-Y) as a bivariate identity of inequalities. Z has zero constant coefficient. Induction therefore bounds Z by the analytic germ

    Y=(1-t-sqrt((1-t)^2-4Ct))/2.

Even this quadratic majorant is optional. Truncate Z through m and choose a single t>0 with t Q(t,1)≤1. Then Z_m(t)≤t Q(t,Z_{m-1}(t))≤1, starting at Z_{-1}=0. This is the proof adopted in the revision.

For an adversarial check on denominator clearing, put D0=f Delta. Both a and B have denominator D0, J has denominator dividing D0², and a derivative of J has denominator dividing D0³. The product B times such a derivative and the squared plane term are covered by D0⁴. Multiplying the equation by D0⁴ changes no leading term since D0-1 raises weight. Products add shifts. In a Leibniz expansion the derivative lands on one factor at a time, so words on individual copies of H are bounded by the longest path through the formula. Neither a square nor the extra denominator factors concatenate words. In particular w s partial_w is C, which costs a factor bounded by j+1 after binomial normalization even at j=0. The nonnegative series argument therefore uses no prior convergence of the formal solution.

## 1. Rotational fields

Use the paper's w,s, put u=w+s, t=sqrt(u), and write F=|y| phi(w,s), phi=sqrt(f). Work along an outgoing unit geodesic in a plane, with w,s>0. Spherical symmetry confines the geodesic to the plane by reflection. Write theta for its polar angle, oriented so theta increases. A dot means unit-speed differentiation. Put

    v=dot theta/dot t=sqrt(w)/(t sqrt(s)),
    F=dot t h(t,v),      h=t phi/sqrt(s),
    U=w(partial_s-partial_w),   M=phi-2s(phi_s-phi_w),   K=M-2UM.

By the angular length Euler equation p=h_v is constant. Differentiating at fixed t, using s=u-w, gives

    p=sqrt(w) M,    dp/dw=K/(2 sqrt(w)),    dv/dp=t/(s^(3/2) K).

In particular M,K are positive near the Euclidean point. Put Y=dot x. With g the fundamental tensor, the in-plane rotation field projected off Y is partial_theta-pY. Its squared length is h h_vv=s phi K. Indeed g=dF tensor dF + F Hess_y F and g(Y,partial_theta)=p. A rotation about a reference radial line in the plane gives a normal field whose spherical length is sin(theta) after choosing that line as angle zero. Its squared g-length is (h p/v) sin²(theta)=u phi M sin²(theta), by the transverse Hessian of a radial function of angular velocity. Choose the reference line locally so sin(theta)>0. Both fields are Jacobi fields by rotation invariance and time translation of the geodesic.

Here are the parallel-frame details. For the half-spray G let N=G_y and use covariant differentiation along the curve given by dot plus N. Linearizing the geodesic equation gives the Jacobi equation with endomorphism 2G_x-dot N-N², whose trace is the paper's Ricci scalar. This derivative preserves g along the geodesic. In fact for the energy L=F²/2, vertically differentiate

    2g_ik G^k = y^k L_{x^k y^i} - L_{x^i}

and symmetrize in i,j. The result is dot g=N^T g+gN. Homogeneity gives dot Y+NY=0. Reflection in the plane preserves the derivative and splits the screen Y-perp into two invariant lines. A unit section of either line is therefore parallel. Consequently the trace is minus the sum of the two second length derivatives divided by the lengths, since the tangential Jacobi field Y has zero curvature. With

    L1=sqrt(s phi K),    L2=sqrt(u phi M),    dot theta=sqrt(w)/(u phi),

we have L2² dot theta=p. The mixed terms from differentiating L2 sin(theta) cancel and

    Ric = -ddot L1/L1 - ddot L2/L2 + (dot theta)²                 (unit speed).

## 2. Conversion to the original variables

Use the derivative T with respect to u at fixed p²=w M². Differentiating this conservation law gives

    B=-M_s/K,    T=partial_s-2B U,    T w=2wB,    T s=d=1-2wB,
    dot = (2 sqrt(s)/phi) T,    a=T(phi)/phi.

In particular T log M=-B. Differentiating T(w M²)=0 with respect to w at fixed u gives T log(MK)=-2B+2UB, so T log K=-B+2UB. Direct substitution yields the same B and a as the paper, with Delta=phi³ K. Let b=a-B, c=b+2UB. Then

    2T log L1=d/s+c,    2T log L2=1/u+b.

For either length, writing g0=2T log L, its contribution -phi² ddot L/L is -2s T g0-(d-2sa)g0-s g0². The angular term contributes w/u². The poles cancel, leaving

    Ric/|y|² = 2B-2T d+d(2a-3c-b)+2sa(c+b)-s(c²+b²)-2s T(c+b).

This agrees identically with the direct trace. The factor phi² comes from converting the unit velocity to Euclidean length one. Although T uses fixed momentum only on the outgoing patch, the last expression has no axis denominators and extends by continuity and reversibility.

This also gives an alternative route to the leading operator. With f=1+wH, the weight-preserving B is -(1+s partial_s)(1+w partial_w)H and a has positive shift. The leading b,c are -B and -(1+2w partial_w)B. The term T d raises weight since w T B=w partial_s B-2wB UB. Substitution recovers exactly the diagonal operator of the paper. The four-letter estimate applies again because sT=s partial_s-2B sU and sU=w s partial_s-s w partial_w. Thus the convergence argument can start from the Jacobi formula alone.

[Symbolic check](scripts/schur_jacobi_identity.py) verifies the conservation identities, determinant, log derivatives and both cancellations without any Taylor truncation. An initial derivation incorrectly used 4wB for T w. Differentiation of p² fixes it to 2wB, confirmed independently by dot u=2 sqrt(s)/phi and the spray.

## 3. Averaged Schur identity

[Villaseñor, Theorem 4.1, equations (26)–(28)](https://arxiv.org/pdf/2304.08933) applies to a positive definite full-slit Einstein metric in dimension at least two. In dimension three it gives d lambda = -6 times the fiber average of the covector with components F^(-2) Pscalar_|0 y_i. Here P_i is the mean Landsberg tensor in that paper's sign, and Pscalar is the g-trace of P_{i|j}-P_i P_j+(P_{i|0})_{.j}. The following computation tests the first nonzero order independently of applying the theorem. It does not claim to verify a nonlinear identity by truncation.

Write r=|y|, e=y/r, z=x.e, X=x-ze, u=|x|², and Y0=y.partial_x. The degree-four perturbation of F² is

    h4=-29 u² r²/480+17u(x.y)²/240-(x.y)^4/(96r²).

To leading order log sqrt(det g)=Delta_y h4/4. The trace of the Chern coefficients is its horizontal derivative, and div_y G is its derivative along the geodesic by metric compatibility above. Thus P_i=partial_{y^i} div_y G-Gamma^a_ai has leading term Y0 partial_{y^i}(Delta_y h4/4). The derivative of the y coefficient in Y0 cancels the Chern trace. In particular

    P_i=(5z²-u) X_i/16 + O(|x|^5),
    Pscalar=div_x P + div_y(Y0 P) + O(|x|^4)=(u-3z²)/4 + O(|x|^4),
    Pscalar_|0= -x.y + O(|x|³).

At these orders the connection corrections are higher since G and N start at base degree three. All errors are uniform on the Euclidean unit sphere. The averaging density there is Euclidean to leading order. Since the mean of e_i e_j is delta_ij/3, the predicted gradient is 2x+O(|x|³), as required. The leading P_i is already nonzero on x perpendicular to y for small nonzero x. Reversibility does not annihilate the averaged integrand, which is even in velocity.

[Exact leading-order check](scripts/schur_radicals_and_average.py). The curvature and convergence arguments establish the full equation. The averaged calculation independently checks its normalization and explains how the weakly Landsberg obstruction is avoided.
