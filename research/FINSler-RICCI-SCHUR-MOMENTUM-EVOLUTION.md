# Prescribed-expansion near-quadratic Einstein cosmologies: momentum-space existence

10 December 2026. This resolves the axis-inclusive local existence problem from FINSler-RICCI-SCHUR-NEAR-QUADRATIC-COSMOLOGY.md. There is an exact smooth homogeneous/isotropic Lorentz-Finsler solution near comoving directions for any prescribed positive smooth scale factor on a compact time interval, and arbitrarily near-quadratic solutions on a fixed cone for expansion histories near de Sitter. No PW imposed; no regular light-cone extension or observational viability claimed.

## 1. Conserved momentum and exact curvature identity

On I x R³, use proper cosmological time T and L=-a² f(T,z)², a=y^T>0, z=|w|/a. Take f even analytic in z locally, f(T,0)=1, and f positive and strictly concave near the axis. Spatial momentum on L=-1 is pi=-grad_z f; its magnitude r=-f_z is conserved by translation symmetry. Legendre-transform f with E=f+rz, so z=E_r and f=E-r E_r. For quadratic FLRW with scale A, E=sqrt(1+r²/A²). Define U=E_rr, V=E_r/r, with the continuous axis value V=U. Fix T derivatives at constant conserved r, denoted by dots. Reconstruct the function E from U with E(T,0)=1, E_r(T,0)=0:
 E=1+int_0^r (r-s)U(T,s) ds,
 V=mathcal A U=int_0^1 U(T,sr) ds,
 f=1-mathcal B U=1-int_0^r s U(T,s) ds.
If U,V,f positive then z=r V is strictly increasing with r, the Legendre inversion gives an even smooth f(T,z) and L is Lorentzian. In fact for a general velocity the spatial block of g_L is -f Hess_z f - grad_z f tensor grad_z f; on the unit timelike geodesic its positive screen Gram is -f Hess_z f. In the radial and tangential directions that is diag(f/U,f/V,f/V), and the geodesic direction is orthogonal to the projected screen with norm -1.

Here is the intrinsic curvature calculation. On a unit speed timelike geodesic Y, the spatial translations J_i=partial_xi are Jacobi fields by translation invariance. Their screen projections J_i+pi_i Y are also Jacobi fields, because pi_i=g(Y,J_i) are constant. The canonical dynamical derivative is metric compatible along the geodesic. For a fixed momentum direction the O(2) stabilizer forces the dynamical derivative on these radial/transverse screen vectors to act diagonally (including reflections, so no transverse skew term). At the axis O(3) does the same. Their lengths are B_r=sqrt(f/U), B_t=sqrt(f/V) in an orthogonal screen frame; after normalization this frame is parallel. The Jacobi equation therefore gives
 Ric_L/L = D_tau² B_r/B_r + 2 D_tau² B_t/B_t,
 D_tau=f^(-1) partial_T at fixed r.
Both Ric and L are two-homogeneous, so it suffices to check unit speed. Differentiating the lengths gives
 lambda= f^(-2)[(3/2) f_TT/f - U_TT/(2U) - V_TT/V + Q],
 Q=(3/4)[(U_T/U)²+2(V_T/V)²-3(f_T/f)²].
This is verified independently from the canonical coordinate spray for an arbitrary symbolic E (script below): since a=1/f and w^i=a z^i along unit geodesics,
 G^T=a² C, G^i=a w^i D,
 C=f_T/(2f), D=C-z_T/(2z).
Use partial_z=U^(-1)partial_r and partial_T|z=partial_T|r-z_T U^(-1)partial_r. With div_y G=a J, J=2C-z C_z+3D+z D_z, the coordinate Ricci contraction yields exactly minus f² lambda times a². The symbolic residual is identically zero for arbitrary jets, not just for trial functions. For the quadratic FLRW reference the same formula gives Ric_L/L=3(H'+H²)+2(r²/A²)H', H=A'/A, verifying the sign and the usual Schur obstruction.

## 2. Regular Banach-space evolution (exact existence)

With X=U_TT, the Einstein equation is precisely the linear equation for X
 mathcal M_U X = 2 Q - 2 lambda(T) f²,
 mathcal M_U X = X/U + 2 mathcal A X/V + 3 mathcal B X/f.
Together with U_T=W, W_T=X, this is a regular evolution on a space of angular functions, not a singular angular differential equation.

Use the Banach algebra of real absolutely summable power series in s=(r/R)², norm sum_j |u_j| for U=sum_j u_j s^j. Multiplication has norm at most the product of norms; functions are analytic on |s|<1. The operators mathcal A and mathcal B are bounded: mathcal A(s^j)=s^j/(2j+1), mathcal B(s^j)=R² s^(j+1)/(2j+2). In the Banach algebra treat R as a parameter including R=0, without trying to reconstruct a physical velocity domain at R=0. At R=0 and U the positive constant u, f=1, V=u and mathcal M_U=(I+2 mathcal A)/u, which is invertible: the multiplier inverse is u(2j+1)/(2j+3), uniformly bounded by u. In a neighborhood of this reference, U,V,f have inverses in the algebra by geometric series, mathcal M_U stays invertible by Neumann series, and its inverse depends analytically on U and R². Thus the right side of the first-order system in (U,W) is locally Lipschitz and smooth (analytic for analytic lambda). The ordinary Banach-space ODE existence and continuous-dependence theorem applies without derivative loss. No formal-series convergence assumption.

Let A(T)>0 be any smooth function on a compact time interval I, with T0 in I. Set lambda=3 A''/A. At R=0, the constant-angular solution is U=A^(-2), W=(A^(-2))_T: Q=(9/4)(U_T/U)² and X= (U/3)(2Q-2lambda), which is precisely the scale-factor ODE. Its trajectory is compact with U>0, so by uniform continuous dependence and continuation on I, for all sufficiently small R>0 the evolution exists throughout I for initial data given by the quadratic FLRW energy E(T0,r)=sqrt(1+r²/A(T0)²) and its first time derivative. These initial U,W tend in the algebra to the constant solution's initial values as R goes to zero. Positivity of U,V,f follows on the real momentum interval by uniform continuity (and the Legendre inversion). Axis evaluation of the exact evolution gives the same scalar ODE as at R=0, so U(T,0)=A(T)^(-2) identically by uniqueness. Therefore the comoving osculating metric is exactly -dT²+A² dx², and comoving curves are geodesics. On any smaller closed momentum interval |r|<=c R, c<1, analytic estimates control angular derivatives, and smooth time dependence follows from the evolution. The reconstructed metric is defined on a common axis-inclusive convex open velocity cone: z(T,c R)>0 has a positive minimum on I. All spatial base points are included. An open time neighborhood of I is possible if A extends smoothly and positively there. This is a true existence theorem, with exact Ric= lambda L.

Conversely, an arbitrary smooth prescribed lambda is realizable locally in this class by choosing a positive local solution of A''=lambda A/3. No claim for an arbitrary lambda on all cosmic time, since A may vanish or the Banach trajectory may leave its domain.

## 3. Fixed-cone arbitrarily near-quadratic theorem

Choose a compact time interval and de Sitter A_ref=A0 exp(H0(T-T0)), H0>0. Its exact E_ref is sqrt(1+r²/A_ref²), with U_ref=A_ref^(-2)(1+r²/A_ref²)^(-3/2), which is an exact trajectory of the Banach system for constant lambda=3 H0². Choose R>0 sufficiently small once and for all, so the entire de Sitter trajectory lies in the invertibility neighborhoods above. For A sufficiently close to A_ref in C² on I, lambda and quadratic initial U,W are close to reference data. Banach continuous dependence implies a solution on the same I and fixed R, uniformly close to the de Sitter solution in U,W. It also implies closeness to the quadratic comparison with scale A. Legendre inversion on a smaller fixed cone including z=0 is uniformly regular; the normalized fundamental tensor tends uniformly to the quadratic one. For smooth histories converging in C^m for every m, all finite derivative norms on smaller compact cones converge by analytic estimates and evolution differentiation. E is analytic in angular variables, smooth in T, and analytic in T for analytic A. There is no need to exclude exactly comoving directions.

The initial slice can be chosen exactly quadratic for every velocity in the cone, and with the same first T derivative as the quadratic FLRW comparison. Nonconstant lambda then forces nonquadraticity somewhere, by the ordinary contracted Bianchi identity if the metric were quadratic everywhere. If lambda is nowhere zero it also precludes Berwaldness on the nonquadratic region. For genuinely small perturbations the rate of lambda variation can tend to zero; no arbitrary fixed variation with arbitrarily small C^m deviation is claimed.

## 4. Numerical illustration

Set A(T)=exp(T-epsilon T²/2), H=1-epsilon T, lambda=3[(1-epsilon T)²-epsilon], on 0<=T<=1. Units H0=1. Use r<=0.3 and quadratic initial E and first time derivative at T=0. Approximate the bounded evolution by truncated power series in s=(r/.3)². The operator is triangular in the coefficients, with diagonal 1/U0+2/(V0(2j+1)), so solve exactly in the finite series ring and integrate time with SciPy DOP853 (rtol=2e-11, atol=2e-13, max_step=.025). Compare with the quadratic metric of scale A(T), using normalized Euclidean operator norm of the component difference in its orthonormal frame. Radial blocks follow directly from the Legendre identities:
 g00=-E²+z² f/U, g0r=r E-z f/U, grr=-r²+f/U, gtan=f/V.
Sampled 101 times and 101 momentum points; degree 10 and 16 results agree:
 epsilon=0: degree 16 max norm 8.89e-16 (quadratic check).
 epsilon=.01: max norm .0003188505967 (0.0318851%), min U=.1341692, min f=.9578263, axis scale relative error <6e-16. lambda changes from 2.97 to 2.9103 (2.01% decrease).
 epsilon=.001: max norm .00003177647457 (0.00317765%), min U=.1330262, min f=.9578263, axis scale relative error <2e-15.
These are sampled floating-point estimates on a finite truncation, not certified continuum bounds. Existence proof above is independent of the numerics. The fixed momentum domain maps to a time-dependent velocity domain containing a fixed smaller cone; r is not the peculiar speed.

## 5. Status and next steps

The exact symbolic coordinate Ricci audit for arbitrary E and arbitrary quadratic A passed. The numerical script actually ran with the results above. No Lean check, no regular null boundary, no photon dynamics, no observational fit, no PW or other gravitational/matter field equations. The earlier isotropic regular-null obstruction remains in force. Next: improve the size of guaranteed cone by inverting the Volterra operator away from small R, explore global momentum continuation/singular null behaviour, and evaluate observables only after a physical theory is specified. The main new mathematical result is prescribed-expansion exact axis-inclusive Einstein-Finsler existence and the fixed-cone near-quadratic theorem.
