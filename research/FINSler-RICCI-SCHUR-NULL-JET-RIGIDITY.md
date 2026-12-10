# Four-dimensional Ricci–Schur rigidity from first-order null data

10 December 2026. Author asks to continue research after obtaining two elementary 4D Lorentzian conic Einstein metrics with nonconstant Einstein coefficient. Focus: regular light cones (or full slit), natural theorems rather than specialized partial classifications. No new counterexample regular at an entire light cone or full slit has been obtained. Instead a short general null-jet curvature identity gives a four-dimensional Schur theorem for a broad class, including regular simple-root alpha-beta metrics without Killing hypotheses. Independent exact nonlinear symbolic checks on three reference Lagrangians passed. No PW equation, prior PW coefficients, or finite Taylor classification required. Original Einstein–Killing manuscript and Lean tree unchanged.

## 1. General theorem on Ricci jets

Let q=L0 be any smooth regular pseudo-Finsler Lagrangian of dimension n, with an accessible regular open null portion in each fiber over a base neighborhood. Let
 L=q+q^(m+1) psi,
where m>=1 is an integer and psi is smooth (-2m)-homogeneous on a one-sided or two-sided neighborhood of the common null portion; assume L regular there too. This includes arbitrary smooth perturbations divisible by q^(m+1). Let D0 denote differentiation along the canonical geodesic spray of L0, so D0=y^i ∂_xi-2G0^i ∂_yi on scalars in the convention xddot+2G0=0.

Then the exact smooth-divisibility identity is
 Ric_L-Ric_0 = [(m+1)(2m+2-n)/2] q^m D0² psi + O(q^(m+1)).
Here O(q^j) means smooth divisibility by q^j, not merely a pointwise estimate; all statements local near the null portion, arbitrary signature with nondegenerate null fundamental tensor.

For m=1 in n=4 the coefficient vanishes:
 Ric_L-Ric_0=O(q²).
Hence the first jet of the Ricci scalar on a regular null cone in 4D is determined by the first jet of the Lagrangian there. This is a comparison theorem even for non-Berwald reference L0. It is not just invariance of the value of Ricci on the cone. In any n>=3, if m>=2, the first Ricci jets already agree. At even n=2m+2 the higher coefficient also vanishes.

## 2. Short invariant proof

Use g0=half vertical Hessian of q, l=g0(y,.)=q_y/2, and G0 the reference spray. Let δ_i=∂_xi-N0_i^a ∂_ya, N0_i^a=∂_yi G0^a, and ∇^B reference Berwald horizontal derivative. We use δ_i q=0 (canonical nonlinear connection), ∇^B_i y=0 (Euler identity y^j ∂_yj N0_i^a=N0_i^a), D0 q=0, D0=y^i δ_i on scalars. No assumption ∇^B g0=0 is needed.

Exact difference of canonical sprays D=G_L-G0:
 4 g_L(D,.)=y^j ∇^B_j (∂_y L)-δ L
             = ∂_y (D0 L)-2δ L.
Indeed ∂_yi δ_j L=δ_j ∂_yi L-(∂_yi N0_j^a) ∂_ya L, and y^j ∂_yi N0_j^a=N0_i^a, so this is just the coordinate Euler-Lagrange formula after subtracting G0. This verifies the comparison for arbitrary reference spray, not only a Levi-Civita connection.

Put f=D0 psi of degree 1-2m. Then the bracket above is
 2(m+1)q^m f l + q^(m+1)(∂_y f-2δ psi).
By homogeneity g_L y = (1/2) ∂_y L,
 g_L^-1 l=(1+(m+1)q^m psi)^-1 (y-q^(m+1)g_L^-1(∂_y psi)/2).
Therefore D=(m+1)q^m f y/2+q^(m+1)V with smooth V, and
 l(V)|q=0=-(2m+1) f/4.
To get last equality use g_L^-1 l=y on q=0, y·∂_y f=(1-2m)f, y·δ psi=f; correction from inverse scalar factor is a multiple of y at null and drops out of l(V). Since dq!=0 on the slit null cone, this equality mod q is sufficient for smooth divisibility. Taking vertical divergence and using Euler gives
 div_y D=[(m+1)(n-2m)/2] q^m f+O(q^(m+1)).

Exact coordinate spray difference formula rearranged via reference Berwald divergence:
 Ric_L-Ric_0=2∇^B_i D^i-D0(div_y D)+2 D·∂_y div_y D-tr((∂_y D)^2).
For the rearrangement, ∇^B_i D^i=∂_xi D^i-tr(N0 ∂_y D)+D·∂_y div_y G0; the cross terms of the standard Ricci expression are exactly these. The first term has leading value (m+1)q^m D0 f because ∇^B y=0 and δ_i q=0. Second term follows from divergence expression.

Nonlinear terms are O(q^(2m)): div D is one-homogeneous, so leading D parallel to y yields 2D·∂_y divD=O(q^(2m)), with remaining q^(m+1)V times derivative O(q^(m-1)). For the square trace write N_D=m(m+1) q^(m-1) f y⊗l+q^m N1. Euler N_D y=2D implies N1 y=O(1) y+O(q), hence l(N1 y)=O(q); also tr[(y⊗l)^2]=q². All square and cross terms thus O(q^(2m)), including m=1 despite finite leading rank-one update at the cone. Since 2m>=m+1, the stated coefficient follows. No expansion of Cartan or Landsberg, no PW identity, no analyticity assumption. Proof only uses exact spray equations, homogeneity and smooth divisibility.

## 3. Schur theorem with quadratic null first jet, especially n=4

Let L be smooth regular Lorentz-Finsler Einstein Ric_L=lambda(x)L on the adjacent timelike domain, with accessible null portion at every base point, and suppose L=h(y,y)+h(y,y)^2 psi for a smooth Lorentzian metric h. First take the null value of the general identity with q=h(y,y). The Einstein equation forces Ric_h(y,y)=0 on an open portion of the h-null cone. Any quadratic form vanishing on such an open cone portion is a scalar multiple of h (in a Lorentz orthonormal frame restrict to sphere; polynomial analytic identity and compare odd/even parts). Thus Ric_h=lambda_h h, with lambda_h constant by ordinary contracted Bianchi (n>2).

For n=4, divide Ric_L=lambda L by q and take the null limit. By section 1 Ric_L=lambda_h q+O(q²), hence lambda=lambda_h. Thus h is Einstein with the SAME coefficient as L, and d lambda=0. This is a Ricci-Schur theorem independent of PW, no Killing assumptions and no restriction on the higher-order velocity dependence of L. It does NOT force L quadratic. It is valid locally on any base neighborhood with the accessible portions at all points, and on connected M by locality.

Corollary: arbitrary smooth alpha-beta ansatz L=B² p(x,A/B²), A=g(y,y), B=beta(y), with smooth base-dependent simple root s0(x) and c(x)=∂_s p(x,s0(x))!=0, regular Lorentzian null directions B!=0 accessible in each fiber. Set h=c(x)(g-s0(x) beta²); Taylor factorization gives L=h(y,y)+h(y,y)^2 psi. On null, g_L=h+rank-one multiple of h(y,.)⊗h(y,.); if h had a kernel it would also be in kernel g_L. Thus h nondegenerate, and the rank-one update is along a null covector, preserves signature (matrix determinant lemma or continuity), so h Lorentzian. In n=4 lambda constant. In particular any fixed-profile alpha-beta with a finite simple smooth root is excluded as a counterexample with regular null boundary, whether the light cones differ or not and whether beta Killing or not. The root and c may vary in x. No claim for singular p, inaccessible null cone, or no finite root. In any n>=3, fixed-profile simple root at 0 and beta Killing for g also gives lambda=lambda_h: m=1 coefficient psi at null equals constant/B² (after absorbing c into h), B conserved along h-null geodesic, so D0² psi=0 at null. Likewise for any n if L-h(y,y) vanishes to order >=3. In n!=4 general case lambda-lambda_h=(4-n)D0² psi at null; this is a necessary identity, not an existence result.

## 4. Schur theorem with Ricci-quadratic first-order reference

More general theorem (n=4): suppose L Einstein as above, and agrees to first order at the common accessible null portion with a regular reference pseudo-Finsler metric q=L0 whose Ricci scalar is quadratic in y. (In particular q can be Berwald, but need not itself be Einstein.) Then lambda is constant.

Proof: at any point in open base set lambda!=0, define a quadratic tensor h by h(y,y)=Ric_0(y)/lambda(x). By section 1 and Einstein equation, h(y,y)=q+O(q²) and L=h(y,y)+O(q²). At null the half-Hessian of h(y,y) differs from g0 by a rank-one null update; nondegenerate and same signature by determinant lemma. Hence h Lorentzian on this base set and has common regular null portion, so section 3 applies and lambda is locally constant there. On a connected base, any nonzero value is constant on its open component; continuity makes that component closed too (locally constant near all points where lambda has that nonzero value). Thus lambda either identically zero or constant nonzero everywhere. This extends the usual Schur condition of Ricci-quadratic L to merely Ricci-quadratic reference first-order null data. No claim that L has quadratic Ricci everywhere.

## 5. Conformal null focusing equation: known boundary identity, independent spray proof

For general positive zero-homogeneous anisotropic factor phi, let L=phi q, regular at a common null portion. Put P=D0 phi/(2phi). Same exact spray formula gives D=P y+q V, with l(V)=-P/2 on null. Indeed 4g_L D=2(D0 phi)l+q(∂_y D0 phi-2δ phi), g_L y=phi l+(q/2)∂_y phi, and use degree-one homogeneity of D0 phi, degree-zero phi. At null div D=nP, N_D=P Id+y⊗∂_y P+2V⊗l, tr N_D²=(n+2)P². Here y·∂_y P=P, 2l(V)=-P, l(y)=0 eliminate cross trace. Berwald divergence at null ∇^B_i D^i=D0 P. Since div D degree one and D=P y there, the exact difference formula gives
 Ric_L-Ric_0=(n-2)(P²-D0 P) on null.
Equivalently, on any affinely parametrized q-null geodesic gamma with u=phi(gamma,gamma')^-1/2,
 Ric_L(gamma')=Ric_0(gamma')+(n-2)u''/u.
For an Einstein L its null Ricci vanishes, hence u''+[Ric_0(gamma')/(n-2)]u=0.
IMPORTANT literature attribution: this null VALUE transformation already follows exactly from Inagaki–Javaloyes–Marçal, Null flag curvature of anisotropically conformal pseudo-Finsler metrics, arXiv:2611.21002, Theorem 5.3 and Corollary 6.4 (opened HTML, verified equations 5.10 and 6.5). Our spray proof is an independent derivation, not a novelty claim for the formula itself. Their formula controls the value on null, whereas section 1 is about the normal jet as well; no direct equivalent first-jet theorem located yet, but priority not exhaustively audited.

Consequence: if q is null-geodesically complete on the common cone and Ric_0>=0 on its null directions, u>0 is concave on R along every null geodesic, so u constant (any nonzero derivative would contradict positivity in one time direction). Then Ric_0=0 on null and phi constant along lifted q-null geodesics. In the case q is Lorentzian quadratic, q is Einstein. This does not generally force phi independent of direction or of x.

More specific new corollary: flat quadratic cone on the entire base R^4, L(x,y)=phi(t,y) q(y), t=b(x) any nonzero linear coordinate, positive phi smooth on an entire common regular null portion for all t (with enough directions b(y)!=0 dense), Einstein L. Along straight null geodesics, positivity on all R forces phi(t,y) independent of t on null directions with b(y)!=0, hence by continuity all null directions. Freeze L at t=0 to get a locally Minkowski reference L0(y) whose first null jet agrees with L (phi difference smoothly divisible by q). In four dimensions section 1 gives Ric_L=O(q²), hence lambda=0. This is a full-base one-coordinate no-go even for direction-dependent conformal factors on the null cone, not just the previously considered e^(2t) L0. Does not apply to a finite time interval, general multidimensional base dependence, or nonquadratic cone. No assertion that phi itself constant off cone.

## 6. Exact checks and status

Actually executed /tmp/ricci_null_schur.py: flat Lorentz seed q/a²=z²-1, L/a²=q/a²+f(t)(q/a²)², symbolic n,f,f',f''. Full nonlinear radial canonical spray and Ricci, null value zero, coefficient (4-n) f''. In n4 second coefficient 3(f''-2 f'^2). The single-term ansatz does not provide nonconstant lambda in n4 (and higher-order residual in other dimensions generally nonzero). /tmp/ricci_null_schur_nonquad.py: nonquadratic locally Minkowski seed q/a²=(z^4-1)/2, same perturbation, exact coefficient (4-n) f''. /tmp/ricci_null_schur_general.py: q/a²=c(t)(z^4-1)/2, L=q+f(t) q²/a², with symbolic c,c',c'', same null value of Ric difference, coefficient (4-n)(f''+3c'f'/c+2c''f/c), exactly D0²(f/a²) on null. All three scripts passed. The consolidated script below retains those tests (no new full general arbitrary angular symbolic computation). The proof of section 2 is independent of the radial tests. No Lean verification or external proof review.

Literature: Villaseñor arXiv:2304.08933 (opened HTML) gives Schur theorem for regular positive-definite weakly Landsberg and for Ricci-quadratic pseudo-Finsler metrics, explicitly discusses pseudo-Finsler open problem. Inagaki et al. arXiv:2611.21002 (Nov 2026) gives known null value formula above. No exhaustive novelty claim for new jet or Schur results. Prior explicit 4D conic example remains valid on its stated domain, not regular at null, and is consistent with all these obstructions. User's goal of a regular full-slit counterexample remains open, as does a regular complete light-cone example. Natural next research: direction-dependent first null jet on a quadratic cone, or genuinely nonquadratic cone; use null focusing equation and 4D first-jet invariance to reduce the search to null data. Avoid repetitive local profile exceptions. Original manuscript and Lean tree unchanged.
