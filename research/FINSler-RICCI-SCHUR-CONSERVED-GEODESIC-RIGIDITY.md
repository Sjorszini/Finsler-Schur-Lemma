# Geodesic-first constructions: additive optical co-spheres and magnetic circle bundles

12 December 2026. Following the author's request to exploit conserved quantities and higher-dimensional trace cancellations, instead of continuing the two-base perturbative proof. Two exact curvature formulas and rigidity results are obtained. They apply to smooth full-slit metrics, and the second allows nonreversibility. **No simpler nonlinear counterexample or positive ODE existence theorem has been obtained.** The previous scalar-majorant construction is not modified.

Use Heefer's thesis conventions: L=F², g_ij=barpartial_i barpartial_j L/2, xddot^i+G^i=0, N_i^j=barpartial_i G^j/2, Ric=R^i_ij y^j. Use K=F* for the dual norm and H=K²/2. All curvature traces are two-homogeneous, and Einstein means Ric=lambda(x)L without a factor n-1 absorbed in lambda.

## 1. Additive optical co-spheres: simple Newton flow

Let (N,gamma) be an arbitrary d-dimensional Riemannian manifold, d>=1, and take M=N x R^m, m>=1, n=d+m>=3. Indices A,B refer to N. The z-coordinates in R^m are cyclic. Prescribe the unit co-sphere by
    |p_x|_gamma²=h(x,q)=a(x)+B(q),    q=|p_z|²,
where B is a fixed smooth function, and suppose this describes the boundary of a regular strongly convex dual unit ball on the entire slit. Absorb B(0) into a, so B(0)=0. Necessarily a>0, and the component of h>=0 containing q=0 ends at the axial value of q. We use only the physical branch of the co-sphere. Write
    b=-B', c=b+2q b', f=h+q b, T=h c+q b².
Primes here are q derivatives. Strict convexity and block reflection symmetry give b>0, f>0 and T>0 on the interior with h>0; b(0)>0. For example the first two follow by the outward support normal, and T is proportional to the negative radial second derivative of sqrt(h) as a function of |p_z|. c itself need not be positive away from zero.

At unit K=1 Hamilton's equations give
    y^A=p_x^A/f,    y^alpha=b p_z^alpha/f.
The momentum p_z, hence q, is conserved. Changing parameter by d tau=f ds gives
    dx/ds=p_x^sharp,    nabla_s(dx/ds)=grad_gamma a/2,
    dz/ds=b p_z (constant).
Thus all projected curves are described by one Riemannian Newton equation, independent of the angular shape B. This is the intended geodesic-first construction.

### Full spray and curvature

In the homogeneous extension use q=|p_z|²/K², R=F²/f², U=|y_x|_gamma², V=|y_z|². The unit identities and homogeneity give
    U=R h,    V=R q b².
Taking derivatives at fixed remaining arguments yields
    R_U=C=c/T,  R_a=-R C,  q_U=-q b/(R T),  q_a=q b/T,
    f_a+R f_U=1.
In particular R_Ua=-R_U²-R R_UU. Denote ell=grad_gamma a, A=da(y_x), and H_a=Hess_gamma a.

From the mechanical equations the full spray is a projective deformation:
    G=Gbar+2 P y,
    Gbar^A=Gamma^A_BC y^B y^C-R ell^A/2, Gbar^alpha=0,
    P=A/(2f).
Here P is the projective factor, not a momentum magnitude. The geodesic vector field of Gbar is Sbar=y.partial_x-Gbar.partial_y. Direct differentiation in normal coordinates, using the full-spray trace
    Ric=div_x G - (y.partial_x div_y G)/2
                  + (G.partial_y div_y G)/2-tr(G_y²)/4,
gives
    Ricbar=Ric_gamma(y_x,y_x)-R Delta a/2
        +C H_a(y_x,y_x)/2+3 R C |ell|²/4-3 C² A²/4.
In the intermediate calculation div_y(Gbar-Gamma yy)=-C A; the terms R_Ua+R R_UU combine to -C². The standard projective identity Ric=Ricbar+(n-1)(P²-Sbar P) applies with this full spray convention, and
    Sbar P=H_a(y_x,y_x)/(2f)+R |ell|²/(4f)-A²/(2 f²).
Consequently, for e=y_x/|y_x| and N0=n-1,

    f² Ric/L =
         h Ric_gamma(e,e)-Delta a/2
        +h(C-N0/f) H_a(e,e)/2
        +(3C-N0/f)|ell|²/4
        +3h(N0/f²-C²) da(e)²/4.                    (1)

This is valid for h>0, with extension to axes by regularity of the underlying norm. It is an exact arbitrary-dimensional formula, not a small-deformation approximation. Independent Cartesian Hamiltonian jet checks are in the reproduction script, section 4.

### Rigidity for d>=2, arbitrary smooth B and arbitrary curved gamma

**Theorem.** In this entire additive family the Einstein coefficient is constant. On the open set da!=0 the metric is Riemannian if d>=2. No analyticity assumption on B or a is needed.

Proof for d>=2. At a fixed x the equality for all horizontal unit directions e at each q forces
    (Ric_gamma)^TF + u(q) (H_a)^TF + v(q)(da tensor da)^TF=0,
where
    u(q)=(C-N0/f)/2, v(q)=3(N0/f²-C²)/4.
The trace-free operation is with respect to gamma. At q=0, f=a, C=1/a. Subtract the q=0 identity, and put u0=u(0), v0=v(0). On an open neighborhood where da!=0, the tensor (da tensor da)^TF is nonzero (d>=2). Eliminating H_a from the identities at any two fixed q values gives
    (u(q1)-u0)(v(q2)-v0)=(u(q2)-u0)(v(q1)-v0).       (2)
Crucially all these coefficient functions depend on the base only through the scalar value a(x), and a takes an interval of values in this neighborhood.

Here is an elementary pole argument using only rational functions of a, not analyticity of the Finsler norm. For fixed q write
    f=a+F_q, F_q=B(q)+q b(q).
If c(q)!=0, write C=1/(a+G_q) with G_q=B(q)+q b(q)^2/c(q); if c(q)=0 then C=0. Suppose F_q!=0. At the formal rational-variable point a=-F_q, u(q)-u0 has a genuine simple pole and v(q)-v0 has a genuine double pole. Indeed u0 and v0 are regular there. If G_q differs from F_q (or C=0) the pole coefficients are -N0/2 and 3N0/4. If G_q=F_q they are (1-N0)/2 and 3(N0-1)/4. All are nonzero since n>=3. Therefore
    (v(q)-v0)/(u(q)-u0)
has a pole at a=-F_q for every q with F_q!=0.

Equation (2) is a rational-function identity in a, since it holds on a real interval of a values. It says all these ratios, wherever the denominator is not identically zero, must be one and the same rational function. Fix any interior q in the physical range at a point with da!=0 and shrink the neighborhood so the full interval from 0 to that q remains physical at all its points. If F_q were nonzero anywhere in this interval, continuity and F_0=0 would give infinitely many distinct nonzero F_q, hence infinitely many poles of one rational function. Impossible. Thus F_q=0 on the entire interval, and differentiation gives q b'=0. We may choose any interior q at the point, so B(q)=-b0 q throughout the physical range there. The co-sphere is an ellipsoid; the associated metric is Riemannian. This holds at every point of the open da!=0 set. Ordinary Schur makes lambda locally constant there.

On the interior of da=0, a is locally constant and the norm is a fixed Minkowski combination of the norms on gamma and R^m. The product Riemannian parallel transport preserves it, so it is Berwald with the product affine connection and Ricci quadratic in velocity. Wherever lambda!=0 the Einstein equation makes L quadratic; elsewhere on the interior of lambda=0 its differential is zero. Ordinary Schur plus continuity therefore gives d lambda=0 on that region too. The two open sets (da!=0 and the interior of da=0) are dense together; continuity of d lambda finishes the proof on each connected domain.

### One horizontal dimension d=1

Choose arclength x. In (1), Ric_gamma=0. Let a'=da/dx, a''=d²a/dx² and keep B primes separate. The constant and linear coefficients in q of f² Ric/L are
    [q^0] = -N0(a a''-(a')²)/(2a),
    [q^1] = b(0)(N0-1)(2a a''-3(a')²)/(4a²).
Since f=a+O(q²), the Einstein equation forces 2a a''=3(a')². Thus ((a')²/a³)'=0 and lambda=-N0 (a')²/(4a³) is constant. This argument does not assert that every zero-coefficient solution in d=1 has quadratic B. It suffices to rule out the required varying coefficient.

In conclusion the simple dimension-independent Newton dynamics does not give a new Ricci--Schur counterexample, even with arbitrary curved horizontal geometry, multiple cyclic dimensions, or a nonanalytic angular profile.

## 2. Magnetic circle-bundle construction

An alternative geometric mechanism uses curvature of a cyclic direction itself. Let M=N^d x R locally, d=n-1>=2, with a connection one-form theta=dt+omega on the cyclic direction. Let Omega=d omega, and write its skew endomorphism J^A_B=gamma^AC Omega_CB. In an orthonormal horizontal frame ||J||²=sum_AB Omega_AB². Let v=y_x and w=theta(y). Prescribe any fixed smooth strongly convex positive norm depending on (|v|_gamma,w), not necessarily reversible. Equivalently, on the dual side
    K=P0 k(q),  P0=|p_x-p_t omega|_gamma, q=p_t/P0.
The function k is arbitrary, subject to full-slit smoothness and strong convexity. Both P0 and p_t are conserved under the Hamiltonian flow, since P0² is the magnetic kinetic energy and the Hamiltonian depends only on these two commuting integrals. On unit K=1,
    |v|=m(q)=k-q k',    w=k',    kappa=q m.
For arbitrary affine velocity kappa=p_t |v|/P0 is one-homogeneous, and a smooth function of U=|v|²,w on U>0, extending in velocity to the axes. With the convention J above, Hamilton's equations are
    nabla_tau v=kappa Jv,    dot w=0.
The horizontal projected motion is a magnetic geodesic with conserved speed and charge.

### Exact Ricci identity

Use the full canonical spray from these equations:
    G^A=Gamma^A_BC v^B v^C-kappa (Jv)^A,
    G^t=partial_A omega_B v^A v^B-omega_A G^A.
In normal coordinates and a gauge omega=0, partial_A omega_B=Omega_AB/2 at the point, the vertical row of G_y vanishes. The vertical divergence is simply 2 Gamma^A_AB v^B, including before taking the gauge: the derivatives of kappa with respect to w arising from the horizontal and vertical rows cancel; its horizontal derivative at fixed w is radial and annihilates Jv. The magnetic contribution to div_x G is
    -kappa (nabla_A J^A_B) v^B - kappa_w |Jv|²/2.
The horizontal velocity Jacobian of the magnetic part is
    -kappa J - 2 kappa_U (Jv) tensor v.
The trace of its square is -kappa² ||J||² - 4 kappa kappa_U |Jv|². Substitution in the canonical trace proves

    Ric = Ric_gamma(v,v)
            - kappa (div_gamma J)(v)
            + (kappa kappa_U-kappa_w/2)|Jv|²
            + kappa² ||J||²/4.                          (3)

Here kappa_U and kappa_w hold the other variable fixed. In the Riemannian reference F²=U+w², kappa=w, and (3) recovers the standard connection-metric Ricci trace. No curvature of the magnetic field was assumed constant. The exact coordinate checks used nonconstant Omega, with nonzero divergence, and a nonquadratic dual energy.

### Fixed-shape magnetic rigidity in all dimensions, without reversibility

**Theorem.** If the above full-slit metric is Einstein, lambda is constant.

Write beta(q)=kappa kappa_U-kappa_w/2 at unit speed. It is independent of x because the shape is fixed. For any q with kappa!=0 and any unit horizontal e, compare v=m e and v=-m e in (3), with w fixed. This forces div_gamma J=0 everywhere, without using full reversal of the velocity.

At the positive vertical axis, the angular norm is smooth and regular. The limiting kappa_+ is a fixed nonzero constant: in momentum coordinates kappa=p_t H_P/P, and H_P/P has a strictly positive finite limit by the positive horizontal Hessian of H at that axis. Hence
    lambda=C0 ||J||², C0=kappa_+²/4>0.
At q=0, m0=k(0)>0, kappa=0 (even if w=k'(0) is nonzero). Moreover kappa_w>0 at q=0: kappa=p_t H_P/P, and partial p_t/partial w at fixed v is g_tt>0 by Legendre invertibility. Therefore beta0=beta(0)=-kappa_w/2<0. Equality in every horizontal direction at q=0 gives the tensor identity
    Ric_gamma=(lambda/m0²) gamma-beta0 J^T J.             (4)

There are two cases.

* If J^T J has a nonzero trace-free part anywhere, use (4) at that point and compare all directions for each q in (3). This forces beta(q)=beta0 for the entire fixed shape. Since J is nonzero at that point, lambda>0 there. The scalar equality at that same point gives
    m²/m0²+kappa²/(4 C0)=1.
With kappa=q m, this yields
    m=(m0^(-2)+q²/(4 C0))^(-1/2).
Integrating k-q k'=m gives
    k(q)=sqrt(m0²+c0 q²)+d0 q, c0=m0^4/(4 C0)>0,
with the same constant d0 on both halves by smoothness at zero. Full-slit positivity gives |d0|<sqrt(c0). Thus the dual norm is a Riemannian dual norm plus a linear cyclic momentum; its primal norm is Killing navigation from the Riemannian metric
    alpha²=|v|²/m0²+w0²/c0.
For completeness, we do not need a navigation theorem to finish: set A0=m0²/c0. Translation of the unit indicatrix gives v unchanged and w=w0+d0 at unit speed. Then kappa=A0(w-d0 F) for arbitrary velocities. At unit speed F_w=p_t, F_U=P0/(2|v|), and hence kappa F_U=p_t/2. It follows directly that beta=-A0/2, independent of d0. Formula (3) on corresponding unit velocities for F and alpha is identical. Therefore alpha is Riemannian Einstein with the same coefficient lambda, and ordinary Schur proves constancy.

* Otherwise J^T J=j² gamma everywhere, allowing j²=0. Equation (4) and lambda=C0 d j² give
    Ric_gamma=(C0 d/m0²-beta0) j² gamma.
The coefficient in parentheses is strictly positive. If d>=3 ordinary Schur on N implies j² is constant. If d=2, div_gamma J=0 and J is a scalar times the local parallel oriented area endomorphism, so that scalar is constant locally and again j² is constant. Thus lambda is constant in either case.

This proves the result on a connected local base domain. In particular dimension five does not yield a trace cancellation from a self-dual two-form on a four-dimensional base. On a Ricci-flat horizontal base the vertical axis forces a positive lambda wherever J!=0, but at zero cyclic momentum the magnetic contribution is negative, so a varying self-dual harmonic field cannot solve the Einstein equation. On a curved base the tensor identity (4) makes the same mechanism rigid. The proof covers arbitrary smooth fixed angular profiles, not a finite algebraic ansatz.

## 3. Assessment and scope

The two constructions were selected to reverse the previous approach: prescribe conserved quantities and simple projected geodesic flows, then compute Ricci. The resulting formulas (1) and (3) really are simpler than an unrestricted angular evolution. The rigidity comes from full-slit comparisons, not from analyticity or failure of a numerical search. Merely changing the dimension or dropping reversibility in the magnetic fixed-shape construction cannot help.

The remaining geometric possibility would combine genuinely base-dependent angular shape with magnetic curvature or with another nontrivial conserved integral, so that neither fixed-shape tensor comparison applies. The present results do not rule that out. But the simplest candidates in this direction are now excluded, and there is no evidence yet for a regular scalar ODE solving that larger problem. Do not equate these obstructions with a nonexistence theorem for arbitrary Finsler Einstein metrics. No further speculative convergence work is recommended unless a new structural mechanism is identified. The original scalar-majorant example remains the preferred exact counterexample.

For context, a targeted literature search found Chen--Shen--Zhao warped-product Einstein equations and Cheng et al., *Einstein Finsler metrics and Killing vector fields on Riemannian manifolds*, arXiv:1609.03055, on related classes of fixed-shape (alpha,beta)-metrics. The present proofs are derived directly from the Hamiltonian and canonical spray; no exhaustive novelty claim or independent human review.

## 4. Executed independent checks

The [reproduction script](scripts/schur_conserved_shell_audit.py) computes the canonical G=H_pp H_x-H_px H_p through degree two in local coordinates by expanding H through degree four in base and momentum increments. It then uses N=G_p H_pp^-1/2 and the full curvature trace, converting fixed-momentum to fixed-velocity derivatives. For the additive family it solves the implicit quadratic energy equation for B(q)=-q-q²/3 through degree four. For the magnetic family it takes H=(P0²+p_t²+p_t^4/[10(P0²+p_t²)])/2 with nonconstant connection curvature. These are regular test norms at the sample directions, not Einstein metrics. For the curved cases use the stereographic metric gamma=(1+K0 |x|²/4)^-2 delta.

The following eight exact equalities between the direct canonical trace and (1) or (3) were executed successfully:
    n  horizontal d   model     K0     Ric
    3       2         additive   0     -1168071243936/9345108378529
    3       2         magnetic   0     -49903767109134693/118892267788409800
    5       4         additive   0     -713461970299392/2697973859476973
    5       4         magnetic   0     -16164813493327877407/76786743943679607000
    3       2         additive  2/7     236181710784/9345108378529
    5       4         magnetic  2/7     557854537436490330011/537507207605757249000
    5       2         additive  2/7    -340375301214319096405738560/10956729026305980295499932811
    5       1         additive   0     -139251350190237545664/2063706218905641304379
The one-horizontal-dimensional q expansion was also checked symbolically. One container transport error interrupted delivery of the extended test output; the script was rerun and all eight cases passed. These checks supplement, but do not replace, the mathematical derivations above.
