# Variable planar profiles: exact integral inversion and compatibility obstructions

12 December 2026. Follow-up to FINSler-RICCI-SCHUR-COMPACT-ANGULAR-ODE.md. Goal: a full-slit counterexample with an elementary evolution proof. We remove the fixed-shape assumption and derive an explicit two-quadrature inversion of the coefficient of the highest base derivative. There are two scalar compatibility conditions. We exhibit non-Riemannian initial jets satisfying both, but a further exact check rules out extension of that particular jet. No new full-slit Einstein metric on a base neighborhood is established.

## 1. Dual norm and exact curvature

On I x R² let the reversible dual Finsler norm be invariant under translations and O(2) rotations in the transverse variables. For covectors with P=|(p2,p3)|>0 write

    F*(t,p)=P k(t,q),    q=p1/P.

The positive function k is even in q. Strong convexity is equivalent on this patch to k_qq>0 and m=k-q k_q>0. To obtain analytic full-slit regularity, require k analytic in q and t at every finite q, and near q=+infinity

    k(t,q)=q [alpha(t)+beta(t)/q²+O(q^-4)], alpha,beta>0,

with the bracket analytic in q^-2; the negative pole follows by evenness. All formulas below for analytic functions can also be interpreted with smooth expansions.

Put p=k_q (p is a scalar slope derivative, not the original covector), r=k_qq. Use unit-speed geodesics, so the Hamiltonian (F*)²/2=1/2 and P k=1. Hamilton's equations give

    dot t=k_q,   dot q=-k_t,   W=p partial_t-k_t partial_q.

In particular no factor P multiplies W: it cancels against P k=1. The transverse momentum P is conserved. The screen projections of the translation Jacobi fields have signed lengths P b1 and P b2, where

    b1=p/sqrt(k r),    b2=sqrt(k/m).

Indeed the dual fundamental tensor in the momentum plane is (p,m) tensor (p,m)+k r (1,-q) tensor (1,-q), with determinant k³ r; its transverse entry is k m. Inverting and subtracting the tangential component of the translation field gives the displayed lengths. The reflection in the momentum plane gives parallel normalized screen lines as in the fixed-shape note. Therefore, on the patches where b1 is nonzero,

    R := W² b1/b1 + W² b2/b2 = -Ric(unit velocity).             (1)

The formula at the turning direction q=0 and the axes is interpreted by continuity; the original strongly convex Finsler metric has smooth curvature there. The exact Einstein equation is R=-lambda(t), not R=-lambda k². The fixed-shape reduction is recovered by setting k=e^(-sigma) k0. This computation uses the trace of the Jacobi endomorphism, which is the thesis Ricci convention.

## 2. Linear equation for the base acceleration

At a fixed base slice, regard k and v=k_t as known. Write h=k_tt. The expression (1) is affine in h and its first two q derivatives:

    R=T_k h+Q(k,v),

where Q is computed from (1) with k_tt set to zero. The only terms containing h in W² b_i/b_i are p² D(log b_i)[h]-p h partial_q(log b_i); here D means the variation of the function of k. Since log|b1 b2|=log|p|-(log r+log m)/2,

    T_k h = p h_q - p² h_qq/(2r) + p² q h_q/(2m)
            - (r+p²/(2m)-p r_q/(2r)+p q r/(2m)) h.        (2)

To invert (2), put h=q p B(q). Direct substitution cancels the undifferentiated B terms and yields

    T_k(q p B) = -p³/(2r q m) * (q² m B_q)_q.             (3)

This is the desired ordinary double-integral inversion. It also exposes two difficulties that cannot be handled by the usual initial-value theorem.

## 3. Necessary and sufficient conditions for inversion on the whole angular interval

Suppose S(q) is even analytic and has an analytic expansion in q^-2 at infinity. We ask for an even analytic acceleration h with h/q analytic in q^-2 at infinity, solving T_k h=S. At the positive turning direction q=0 write

    k=a+b q²/2+d q⁴/24+...,  a,b>0,
    S=S0+S2 q²+....

Equation (2) gives for h=h0+h2 q²+...

    T_k h=-b h0-(b²/a)h0 q²+O(q^4).

Thus a first necessary condition is

    S2=(b/a) S0.                                         (4)

The coefficient h2 is undetermined. This is a regular-singular resonance (the indicial roots at zero are 1 and 2, the even root being 2).

At the axial end, regularity implies q² m B_q ->0, since B=h/(q p) has an even inverse-slope expansion and m=O(1/q). Define

    E(q)=2 r q m S/p³,
    F(q)=integral_q^infinity E(u) du.

The integral converges at infinity, with E=O(q^-3), F=O(q^-2). Equation (3) and the axial condition give q² m B_q=F. Near zero,

    E(q)=2a/b² * [S0/q² + S2-b S0/(2a)+O(q²)],
    F(q)=2a S0/(b² q)+C-2a/b²*(S2-b S0/(2a))*q+O(q³).

Evenness of h requires C=0. Thus the second necessary condition is the finite-part integral

    FP integral_0^infinity 2 r q m S/p³ dq
    := lim_(eps ->0+) [integral_eps^infinity E dq
                       -2a S0/(b² eps)] =0.              (5)

Conditions (4)-(5) are also sufficient. Choose any q0>0 and constant B0, and set

    h(q)=q p(q) [B0+integral_q0^q F(u)/(u² m(u)) du].

At infinity the integrand is O(q^-3) with the required odd inverse-power series, so h/q is analytic in q^-2. At zero C=0 removes the q^-2 term in B_q and (4) removes the q^-1 term. The remaining Laurent series is odd, starting with q^-3. Its primitive has an even Laurent series starting with q^-2, so multiplication by q p gives an even analytic h. Reflect to negative q. This also proves uniqueness modulo h=q p times a constant. That kernel corresponds to a change of longitudinal coordinate at the slice.

The Einstein source is S=-lambda-Q(k,v). In general there are two scalar conditions on this source but only one free scalar lambda. Hence the problem is a constrained evolution, rather than an unrestricted ODE for the angular shape. In particular a stationary slice v=0 forces lambda=0 there by (4), for *any* reversible rotationally symmetric Minkowski norm k, not just the Euclidean one. One cannot obtain a nonzero prescribed Einstein coefficient by simply setting k_t=0 in arbitrary initial data.

## 4. Explicit non-Riemannian admissible initial jets

The compatibility conditions are not empty. At t=0 take the Euclidean dual profile k0=sqrt(1+q²), and put z=q/sqrt(1+q²) in [-1,1]. Write v=k0 u(z), h=k0 H(z). The acceleration operator (2) becomes

    T H = z H' - z²(1-z²) H''/2 -(1+z²) H,              (6)

with primes now d/dz. The two compatibility conditions for the Einstein equation become

    lambda=Q2-Q0,       lambda=FP integral_0^1 Q(z)/z² dz,

where Qj is the coefficient of z^j and FP integral z^j/z²=1/(j-1) for even j. To see the second equality use q m=z, r dq=dz and FP integral_0^1 1/z² dz=-1. The finite parts in q and z agree because the coordinate change is odd, with derivative one at zero.

For reference the exact quadratic term at the Euclidean slice is

    Q = (3/4) z²(1-z²)² (u'')² + z(1-z²)² u u'''
        +(2z^4-3z²/2-1/2)u u''
        +(1+z^4/2)(u')² -(2z³+z)u u'
        +(3/2)(z³-z)u'u'' +2u².                         (7)

This follows by substituting k_t=k0 u, k_tt=0 in (1). For u=A+B z²+C z^4+D z^6 the difference of the two predicted lambdas is

    lambda_axis-lambda_turn
     = -2/15015 * (105105 A C -12012 A D
                    -7865 C²-22100 C D-18340 D²).

In particular the nonquadratic choice

    u=1+(147/11) z^4

satisfies both conditions and lambda0=2624/11. One exact solution of the acceleration equation, choosing the kernel coefficient of z² to be zero, is

    H=2646/11 -294 z^4 +(139944/121) z^6 -(124852/121) z^8.

In fact direct substitution in (6)-(7) gives T H+Q=-2624/11 identically. Thus the explicit dual norm

    F*(t,p)=|p| [1+t u(p1/|p|)+t² H(p1/|p|)/2]

is analytic and strongly convex on the full slit for a sufficiently small common interval of t: it is Euclidean at t=0 and compactness of the covector unit sphere gives uniform positivity of its fundamental tensor. Its Legendre dual is regular. Its Ricci ratio at t=0 is exactly the same nonzero number 2624/11 in every direction. This is an exact curvature statement on a single base slice; the metric is not asserted Einstein off that slice. The first variation is non-Riemannian because the z^4 term in the variation of the squared dual norm is not quadratic in the covector.

## 5. A higher-order obstruction: this particular jet cannot extend

It is important not to infer existence from the successful two-jet calculation. At t=0 the derivative of (1) has the form

    R_t = T_k k_ttt + K(k,v,h),

where K is computed setting k_ttt=0. In the compact Euclidean direction coordinate z, the same compatibility conditions now require

    lambda'(0)=K2-K0=FP integral_0^1 K(z)/z² dz.

For the explicit u,H above, exact rational differentiation gives

    K=-98/1331 * (177193800 z^14 -371247765 z^12
          +268412886 z^10 -83512219 z^8 +9388082 z^6
          +3617955 z^4 -731412 z² -7623).

The turning condition gives lambda'(0)=6448302/121. The axial condition instead gives -9364497408/951665. They are unequal. Therefore no smooth reversible planar rotational Einstein metric with this particular two-jet can extend through t=0. Adding the free z² term to H does not save these data: it is generated by a base reparametrization t -> t+constant*t³/6, which changes the second derivative of k by a multiple of q k_q, keeps k and k_t unchanged, and leaves lambda'(0) unchanged. An extending solution with another kernel coefficient could therefore be pulled back to one with the tested coefficient zero.

For reproducibility, the compact-variable computation of K uses A(t,z)=k(t,q)/sqrt(1+q²), d0=1-z²,

    P=z A+d0 A_z,   B=A-z A_z+d0 A_zz,   M=A-z A_z,
    W=P partial_t-d0 A_t partial_z,
    b1=P/sqrt(d0 A B),   b2=sqrt(A/(d0 M)).
    
Use A=1+t u+t² H/2, expand W log|b_i| through degree two in t, and compute R=W(W log|b1|+W log b2)+(W log|b1|)²+(W log b2)² through degree one. The t coefficient is K. The calculation is in a rational polynomial ring and does not rely on numerical sampling. The accompanying script reproduces the checks.

## 6. Assessment

The variable-profile problem now has a completely explicit ordinary integral inverse at each base slice, with necessary and sufficient angular conditions. The first compatibility condition fixes the scalar Einstein coefficient, while the second imposes a separate constraint on the angular Cauchy data. The example above shows this constraint can hold without a quadratic first variation, but it does not automatically propagate. The simple initial-value strategy is therefore insufficient. An actual proof needs a constraint-preserving evolution, additional geometric freedom, or a different ansatz. No derivative-loss-free evolution theorem is claimed: Q involves angular derivatives up to third order, and control of the inverse on suitable function spaces would also need to be established. The prior spherical proof remains the full-slit construction in the repository. No independent review, formal verification, or literature priority claim.
