# Further closed-form trials: navigation, dual co-sphere shear, five-dimensional resonance

12 December 2026. Companion to the [general rational pole obstruction](FINSler-RICCI-SCHUR-GENERAL-RATIONAL-POLES.md). The search resumed at the author's request. These are restricted negative results and exploratory numerical tests; no new regular Einstein counterexample was obtained. The scalar-majorant construction remains the preferred positive result.

## 1. One-coordinate navigation on an arbitrary Minkowski norm

Let K(p) be any positive strongly convex Minkowski norm on covectors (not necessarily rotational or reversible). On an open subset of R^n, let the dual Finsler norm be

    F*(x,p)=K(p)+W^i(t)p_i,       t=x^1,

where W depends only on t, and assume F* is positive and regular on the whole slit. In particular write h(t)=W^1(t). This is navigation with fixed Minkowski sea and an arbitrary wind varying in just one coordinate; the wind need not be parallel to that coordinate.

**Claim:** If the Legendre dual primal metric is Einstein, its coefficient is constant, specifically lambda=-(n-1)(h')²/4 with h''=0.

Proof. Use unit geodesics and Hamiltonian (F*)²/2. All transverse momenta p_A (A=2,...,n) are conserved. Consider the two families with p=±rho dt, rho>0. Put a_±=K(±dt)>0. Then

    dot t=±a_±+h,       dot rho/rho=-h'.

The transverse coordinate fields E_A=partial_A are Jacobi fields by translation invariance. They are perpendicular to the unit geodesic velocity Y, since g(Y,E_A)=p_A=0. The dual fundamental tensor on the unit co-sphere is Y tensor Y+K_pp. At these momenta the first row and column of K_pp vanish by homogeneity; its transverse block is C_±/rho, where C_±=K_{p_A p_B}(±dt) is positive definite and constant. Inverting the block matrix by its Schur complement gives

    g(E_A,E_B)=rho (C_±^-1)_{AB}.

The screen fields span the screen. To justify using their common scale as a Jacobi length without assuming reflection symmetry, the full-spray identities give, for momentum p_i=L_{y^i}/2 and N^i_j=G^i_{y^j}/2,

    g_{ik} N^k_j-g_{jk} N^k_i=p_{i,x^j}-p_{j,x^i}.

This follows by vertically differentiating the canonical spray equation and antisymmetrizing; the third derivatives of L cancel. Hence g(D E_A,E_B)=g(D E_B,E_A) because the metric is translation invariant in all transverse coordinates. Here D=dot+N is metric compatible along a geodesic, and D E_A remains perpendicular to Y. Differentiating the displayed Gram matrix therefore gives D E_A=-(h'/2) E_A, and the Jacobi equation gives

    Ric(Y)=(n-1)[(±a_±+h)h''/2-(h')²/4].

For an Einstein metric this must be the same at the two unit velocities at each base point. Subtracting gives (a_++a_-)h''=0, so h''=0 and the stated lambda is constant. This works even without reversibility. It rules out all fixed-sea one-coordinate navigation, not navigation with two or more independent base variables or a varying sea norm.

## 2. A nonlinear shear of an ellipsoidal dual co-sphere

On a radial interval times a constant-curvature surface, try the explicit algebraic unit co-sphere

    p_t=c(t) p² ± sqrt(1-b(t)p²),     p=|angular covector|.

Radial arclength has normalized the positive and negative axial p_t intercepts to ±1; this is a restricted equal-intercept ansatz. Strong convexity at both radial axes requires b>0 and |2c|<b. The nonlinear shift c p² generally is not a Randers deformation. On the outgoing branch put q=p², r=sqrt(1-bq), E=r+cq. Then the conserved angular momentum formulas of [DUAL-RATIONAL](FINSler-RICCI-SCHUR-DUAL-RATIONAL.md) give the slope norm, and its two Hessian lengths, via

    f=E-p E_p=1/r-cq,
    V=-E_p/p=b/r-2c,
    U=-E_pp=b/r³-2c.

The equation is

    lambda f² = K q V² + sum over j=U,V of (-H_j' - H_j² + H_j f'/f),
    H_j=(log(f/j))'/2,

where K is the constant surface curvature and prime holds q fixed. This is the Jacobi trace formula; it is valid on the positive radial velocity patch, without assuming reversibility of the full co-sphere.

For c!=0 on an interval, the two nonreal roots of r³=b/(2c) give simple complex zeros of U away from zeros of f,V. Indeed f=(3r²-1)/(2r³) there and V=2c(r²-1). The identity is rational in r and therefore continues from the physical interval. If Q(t)=(1-r(t)²)/b(t) is a moving U-zero in the q variable, then H_U=Q'/[2(q-Q)]+O(1). The coefficient of the double pole from -H_U'-H_U² is -3(Q')²/4; no other term can cancel it. Hence both nonreal Q are stationary. Their imaginary parts fix |r|²/b, and their real parts then fix 1/b. Thus b and c are constant, and the radial geodesic curvature trace is zero (the lengths at p=0 are constant). So lambda=0 on c!=0. On the interior of c=0 the metric is Riemannian; continuity and ordinary Schur imply constant lambda throughout. This exact obstruction covers both flat and curved transverse surfaces in dimension three. It is not a classification of all shifted algebraic co-spheres.

## 3. Five-dimensional fixed-shape resonances (numerical search only)

The earlier [compact angular ODE](FINSler-RICCI-SCHUR-COMPACT-ANGULAR-ODE.md) for a conformal norm with flat rotational transverse space generalizes by taking n-2 copies of the transverse Jacobi length b2 rather than one. In the same notation p=k_q, U=k k_qq, V=q U/(k-q k_q), with axial slopes normalized to one, and sigma''=c sigma'^2, the equations are

    U V'=U+(p+U')V+V²,
    -2 U U''+(U')²+4(c+n-3)U+2(1-c)pU'
      +(n-2)[(2c-1)p²+(2(c+1)p+2U')V+3V²]=4c(n-1).

The regular endpoints require U(±1)=0, U'(±1)=∓2, V(±1)=±1 and U>0 in the interior. Reconstruction is as in the dimension-three note. Dimension five is of interest because the singular critical Randers solution has U=2 delta+2 delta², V=1+delta with delta=1-p, solving these equations for every c (checked by exact substitution), but it does not extend to both poles.

At c=3,5,7 the Taylor recursion at p=1 has a free coefficient a of delta^((c+3)/2) in U instead of an inconsistency. For c=3 for instance,

    U=2 delta+2 delta²+a delta³-(3a/2)delta^4+...
    V=1+delta+(3a/5)delta²-(4a/5)delta³+....

This permits shooting a continuous family from the regular endpoint. Reversible solutions would require U'(0)=V(0)=0. Numerical integration from truncated Taylor data did not find either simultaneous zero or a certified full-slit solution. Representative values (entries are U(0),U'(0),V(0)):

    c=3, a=-6:    1.295257,  0.930732, 0.360589
    c=3, a=-5:    1.935321, -1.058566, 0.683168
    c=3, a=0:     4,       -6,        2
    c=5, a=-10:   2.457297, -1.847782, 1.045431
    c=5, a=-20:  lost U>0 before p=0
    c=7, a=-50:   0.520621,  6.840937, 0.138957
    c=7, a=-20:   2.931103, -2.873026, 1.349673

For c=3 used delta=.003, Taylor U through degree 7 and V through 6, rtol=1e-10, atol=1e-12; c=5,7 used delta=.03, U through degree 12 and V through 11, rtol=1e-11, atol=1e-13. Max step .01, stop at U<=1e-8. Tested negative and positive a including large magnitudes; some negative values lose U positivity. Large coefficient and high resonance computations may be sensitive to endpoint truncation. These scans are exploratory, not a proof of nonexistence, not certified analytic endpoint integration, and do not settle nonsymmetric matching of independent north and south solutions. No successful profile can be claimed.

## 4. Search conclusion

The genuinely new general rational rigidity argument is stronger than the ansatz-by-ansatz scans. The most useful future construction work, if continued, should focus on nonrational algebraic norms with several independent radicals, nonlinear navigation with a varying sea, or higher-dimensional geometries not excluded by the complex plane curve argument. No reason has emerged to replace the exact local scalar-recursion counterexample. No independent review, formal verification, or literature priority claim.
