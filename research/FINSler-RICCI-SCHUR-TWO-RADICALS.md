# Two radicals and fixed angular shape

12 December 2026. Two restricted searches for elementary formulas outside the original rational velocity ansatz. These results are independent of the existence proof.

## A trace formula in slope coordinates

On an interval times a round surface of constant curvature K use t for the first coordinate, v for angular velocity, z=|v|/y^t with y^t>0, and F=y^t f(t,z). For a rotationally invariant metric the angular length Euler equation gives conserved p=f_z and parallel angular direction. Hence dz/dt=zD, where

    D=-f_zt/(z f_zz),     W=partial_t+zD partial_z,     A=W(log f)/2.

Constant speed gives G^t=(y^t)² A. The angular half-spray equals the round half-spray plus y^t v B with B=A-D/2. In round normal coordinates put J=2A-zA_z+2B+zB_z. The trace divided by (y^t)² is

    K z² + 2A_t - WJ + 2AJ
      -(2A-zA_z)² - 2A_z z(B-z B_z) - (B+z B_z)² - B².

Indeed the angular background contributes just its ordinary Ricci term, since its Christoffel symbols and the first metric derivatives vanish at the point. Expanding the other terms gives

    R = K z² + 2(A²-WA) + W(D+zD_z/2)
        - D²/2 - zD D_z/2 - z² D_z²/4.                         (1)

Einstein means R=lambda(t) f². No assumption of constant lambda enters.

## Two positive quadratic forms under separate square roots

**Claim.** In dimension three a full-slit regular metric of the form

    f=R1+epsilon R2,   R1=sqrt(a+b z²),   R2=sqrt(c+d z²),

where epsilon is +1 or -1 and a,b,c,d are positive real analytic functions of t, cannot have nonconstant Einstein coefficient. Assume positivity and strong convexity on all directions. This includes sums and regular differences of two spherical Riemannian norms. It does not cover indefinite radicals or arbitrary nested algebraic functions.

Work on a generic interval where lambda is nonzero and the forms are nonproportional. Such an interval exists for a nonconstant lambda unless the metric is Riemannian, in which case ordinary Schur applies. Write q=z², r=R2/R1. Then r²=(c+dq)/(a+bq) is an invertible fractional linear function of q. All terms of (1) and f² are rational functions of r, including the derivatives at fixed z or t by implicit differentiation of r². Equality on the physical interval implies rational identity. For the individual radicals put

    D1=a'/(2a)-b'/b-b'q/(2a),    D2=c'/(2c)-d'/d-d'q/(2c).

Since (R1)_zz=ab/R1³ and likewise for R2, we have

    D=(ab r³ D1+epsilon cd D2)/(ab r³+epsilon cd).              (2)

The cubic denominator has two nonreal roots. Both have nonreal squares, hence correspond to distinct finite nonzero complex q, away from the zero of either radical. Also f≠0 there since r is nonreal. They are simple and vary analytically locally. On a local sheet choose either square root z of q. If D has a pole of order k at z=Z(t) with leading coefficient C, then A has order at most k there. At generic t the leading order 2k+2 in (1) comes only from z²D D_zz/2 and -z²D_z²/4. Its coefficient is

    Z² C² k(k+2)/4,

which cannot vanish. A t derivative at a moving pole increases order by at most one. Since the right side is regular, (2) forces D1=D2 at both q values. The difference is affine in q, so D1=D2 identically.

Use the resulting common W and put A_i=W(log R_i)/2. Direct differentiation gives

    A1=(a'-b'q)/(4a),     A2=(c'-d'q)/(4c).

Equality of slopes of D1,D2 gives b'/a=d'/c, so delta=A2-A1 depends only on t. Put l=epsilon r/(1+epsilon r). Then A=A1+delta l and Wl=2 delta l(1-l). Relative to the trace R for R1 alone, the change is

    2[(2A1 delta-delta'-2 delta²)l+3 delta² l²].

If b≠d, the point r=-epsilon corresponds to finite q. The trace for R1 is polynomial in q by (1), and the Einstein right side (a+bq)(1+epsilon r)² is regular. The double pole forces delta=0. This rational-in-r argument works even if q=0 at that point. If b=d identically, nonproportionality gives a≠c. Then b'/a=d'/c forces b'=d'=0, and D1=D2 implies a'/a=c'/c, again delta=0. Isolated coincidences are covered by continuity.

Now the spray is that of R1, so its trace is polynomial in q. But f²=a+c+(b+d)q+2 epsilon (a+bq)r is not rational in q because r² is nonconstant fractional linear with a simple zero and pole. This contradicts lambda≠0. Proportional metrics are Riemannian, for which constancy follows also from the last paragraph of the [dual note](FINSler-RICCI-SCHUR-DUAL-RATIONAL.md).

## A fixed shape on a curved cylinder

Suppose K≠0 and f=e^sigma(t) g(z) with g smooth and regular at the positive axis. Normalize g=1+z²/2+eta z^4+O(z^6) by constant metric and round surface scalings, which preserve K≠0. Rotational smoothness supplies the even Taylor expansion. Put h=sigma'. Then

    D=-h g'/(z g'')=-h(1-8 eta z²)+O(z^4),
    A=(h+zD g'/g)/2=h(1-z²)/2+O(z^4).

The axis of (1) gives lambda=-2 exp(-2 sigma) h'. The z² coefficient of R-lambda f² is exactly

    K+(3+16 eta)(h'-h²).

Consequently 3+16 eta cannot vanish and h'-h² is constant. Differentiating gives h''=2hh', hence lambda'=0. This excludes all such fixed profiles, even without imposing reversibility. Equivalently a warped norm with a fixed angular shape and variable angular scale reduces to this case by changing the radial coordinate. The coefficient K is essential. The flat transverse case at the exceptional fourth jet is left open by this computation.

[Exact SymPy computations](scripts/schur_radicals_and_average.py) verify (1), the component formulas in (2), and the axial residual. In a preliminary expansion the z^4 coefficient of g² omitted the square of z²/2. The exact coefficient 3+16 eta includes that term.

## Remaining scope

The two-radical proof uses the two nonreal zeros of the cubic and the affine dependence of each component's D on q. Three radicals or algebraic branches with indefinite internal quadratic forms require a different argument. A fixed-shape deformation of the conic family cannot be presumed regular by extending the spray across the missing ray. Neither calculation provides a finite formula for the convergent counterexample.
