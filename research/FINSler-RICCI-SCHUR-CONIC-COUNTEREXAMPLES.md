# Einstein pseudo-Finsler metrics with nonconstant Einstein coefficient: conic counterexamples to Ricci–Schur

10 December 2026. New author priority: investigate whether Ric_L=lambda(x)L can have nonconstant lambda in dimension >=3, in any signature. This note gives a simple exact analytic local ODE construction of positive-definite conic and Lorentzian conic examples in every dimension n>=3. It does NOT settle the standard positive-definite full-slit Ricci–Schur problem or provide a Lorentz–Finsler spacetime with a smooth complete light cone. No elementary closed-form profile found yet. No PW equation is imposed. No priority claim before broader literature and independent proof review. Original Einstein–Killing manuscript and Lean tree unchanged.

## 1. Main result

Theorem. For every integer n>=3 and nonzero real constant K, there exist real-analytic non-Berwald pseudo-Finsler metrics on open conic subbundles of T R^n whose fundamental tensors are positive definite, and others whose fundamental tensors are Lorentzian, satisfying
 Ric_L=K exp(-2t) L.
Here t is the first base coordinate, and the Einstein coefficient is nonconstant everywhere. The domain can be chosen to have convex fibers, if desired, by restricting to a sufficiently narrow open cone of velocities. No full slit claim. Analyticity of the example follows from a regular analytic fourth-order scalar ODE, not a formal expansion or numerical integration.

Proof. Write coordinates (t,x^1,...,x^(n-1)), velocities (a,w), a>0, r=|w|>0, z=r/a. Set
 L=exp(2t) a^2 p(z).
All calculations below are valid at p!=0, p'!=0, W=2pp''-(p')²!=0 and z>0. Fix a positive z0 and choose p initial jets. The resulting domain on the entire base R^n has fibers a>0, |z-z0|<epsilon (or a small convex subcone thereof). All regularity conditions follow from continuity of the analytic ODE solution. Einstein scalar K exp(-2t) has nonzero differential since K!=0.

## 2. Fundamental tensor and spray

Let L0=a²p(z), g0=(1/2) Hess_y L0. In an orthonormal spatial frame at any velocity with first spatial axis along w, the time/radial block and angular eigenvalues are
 [p-zp'+z²p''/2, (p'-zp'')/2; (p'-zp'')/2, p''/2],
 angular eigenvalue p'/(2z), multiplicity n-2.
The block determinant is W/4. The full fundamental tensor g_L=exp(2t)g0. Thus if p'>0,p''>0,W>0, it is positive definite; if p'>0,W<0, it has signature (-,+,...,+). The latter examples below have p<0, so y is timelike.

Standard convention xddot+2G=0, canonical spray
 G^i=(1/4)g_L^{ij}[y^k partial_xk partial_yj L-partial_xj L].
Since only t enters via exp(2t), this reduces exactly to
 G=a y-(1/2)L0 g0^{-1}(dt).
Inverting the radial block gives
 U=1-pp''/W, H=pp'/W, Q=z U+H,
 G^0=a²U, G^alpha=a² Q w^alpha/r.
In particular G is base-independent although L is not. Note U and H use the full half-Hessian metric convention. All formulas are valid for either signature. Direct 4-coordinate vertical Hessian and spray check executed in new script.

## 3. Exact Ricci formula

With N^i_j=partial_yj G^i, Ric_L=2G^j partial_yj div_y G-tr(N²) because G independent of x. Spatial rotations permit evaluation at radial velocity. Differentiating BEFORE setting transverse components to zero gives
 div_y G=a D,
 D=2U-zU'+Q'+(n-2)Q/z=(n+1)U+H'+(n-2)H/z.
The time/radial block of N/a is
 [2U-zU', U'; 2Q-zQ', Q'],
 angular block (Q/z)Id. Thus
 Ric_L/a²=2(U D+H D')-(2U-zU')²-2U'(2Q-zQ')-(Q')²-(n-2)(Q/z)².
Equivalently the compact formula is
 R[p]=(n-1)(U²+2H U')+2H H''-(H')²
        +2(n-2)H H'/z-3(n-2)H²/z².
All dimensions n>=3. New symbolic check verifies the equivalence and independently differentiates the complete four-coordinate spray for arbitrary U,Q, obtaining the same Ricci formula without relying on angular contraction intuition.

Since L=exp(2t)a²p, the equation R[p]=K p gives exactly Ric_L=K exp(-2t)L, with no remaining directional dependence. R[p] depends on at most the fourth derivative of p, and it is affine in p''''. Its coefficient is
 dR/dp''''=2H * dH/dp''=-4p³(p')²/W³.
Nonzero at every admissible initial jet. Consequently solve for p'''' by dividing by this coefficient: a rational, hence analytic, ODE normal form on z>0,p p' W!=0. The ordinary analytic IVP theorem proves local existence and uniqueness for arbitrary initial p,p',p'',p''' satisfying these conditions. No assumption of p polynomial or explicit elementary expression; this IVP defines an exact analytic function. This is the entire existence mechanism.

## 4. Explicit initial value examples

Positive definite, n=4, K=1, z0=1:
 p=2, p'=2, p''=2, p'''=0.
W=4, block determinant=1, angular eigenvalue=1, p>0. At this jet R=-2(p''''+1), so p''''=-2. Differentiating the exact equation once and twice gives p^(5)=13, p^(6)=-54. The convergent Taylor expansion (v=z-1) is
 p=2+2v+v²-v^4/12+13v^5/120-3v^6/40+O(v^7).
The ODE with these four initial values, not the truncated Taylor polynomial, defines the example.

Lorentzian, n=4, K=1, z0=1/2:
 p=-3/4, p'=1, p''=2, p'''=0.
W=-4, block determinant=-1, angular eigenvalue=1, p<0. At this jet R=(512-27p'''')/1024, hence p''''=1280/27. Regular Lorentzian timelike domain near this direction.

Both examples have the identical Einstein coefficient lambda(t)=exp(-2t), with standard Ricci convention Ric=trace spray curvature (no factor n-1). If one uses Ric=(n-1)k L, then k=lambda/(n-1), still nonconstant. Both are genuinely nonquadratic and non-Berwald: p'''' nonzero at initial jet, and Ric=nonzero scalar times nonquadratic L; a Berwald spray would have quadratic Ricci. For general n,K the same initial signatures work and fourth-order coefficient is nonzero; nonquadraticity follows also from ordinary pseudo-Riemannian Schur (n>=3) since lambda nonconstant, regardless of whether a particular fourth derivative happens to vanish.

Convex conic domain if required: restrict to a>0, |w/a-z0 e1|<delta with 0<delta<epsilon and delta<z0; this is the cone over an open Euclidean ball in the section a=1, convex, and lies in the preceding annular domain. Metrics are real analytic in all coordinates and velocities on that domain, which surjects onto all base R^n. No geodesic completeness claim. A local corollary: any prescribed smooth nonzero scalar function lambda with d lambda!=0 near a point is realizable there as the Einstein coefficient of such a conic metric in either signature, by taking t=-log|lambda|/2 as a local coordinate and choosing K=sign(lambda). Analytic lambda gives analytic metric in analytic coordinates. Not a claim for functions with critical points or zeros.

## 5. Boundaries of the result

This construction is not a standard positive-definite Finsler metric on the whole slit tangent bundle. In fact the particular rotationally symmetric exponential-conformal ansatz cannot extend as a positive-definite solution with nonzero K to the time axis r=0. Smooth radial positive-definite extension there forces p=p0+p2 z²+O(z^4), p0,p2>0. Hence U->1/2, H=z/2+O(z³), R->0 as z->0, inconsistent with R=K p0. So it is not appropriate to claim that the full-slit conjecture is solved.

Likewise a smooth finite simple zero p(z*)=0, z*>0,p'(z*)!=0 would give W=-(p')², U=1,H=0,H'=-1 there, and R->n-2, inconsistent with R=K p->0 for n>=3. Therefore these examples are not yet examples of regular Lorentz–Finsler spacetimes with a smooth simple lightlike boundary. The conic metrics are fully regular on their stated open domain, without needing a degenerate Hessian or a dimension-two factor. No matter theory or PW vacuum assertion. The question of full-slit positive definite or full causal cone examples remains of real interest.

## 6. Literature and verification

Actual web search: Villaseñor, Schur theorem for the Ricci curvature of any weakly Landsberg Finsler metric, arXiv:2304.08933, opened full HTML text via arXiv abs. Introduction explicitly separates flag and Ricci Schur; Def 2.2 includes any open conic surjective domain for pseudo-Finsler metrics, and Remark 2.3 excludes proper positive-definite conic domains from the standard Finsler class; Thm 4.4 handles quadratic Ricci in all signatures; weakly Landsberg theorem needs full positive-definite slit. Thus our examples answer the open Ricci-Schur question for general pseudo-Finsler metrics as defined there, assuming correctness of proof, without contradicting their established theorems. The classical full-slit question remains open. Heefer–Villaseñor–Fuster arXiv:2606.07121 Def 2 explicitly states open question for pseudo-Finsler Einstein coefficient; same concept used here. Relevant overlapping literature on Finsler warped products: Chen–Shen–Zhao, and Some Conformal Transformations on Finsler Warped Product Manifolds, Mathematics 11 (2023), 2361, https://doi.org/10.3390/math11102361; that paper gives reduced Einstein equations including a variable scalar, but the searches did not locate an explicit example with verified nonconstant coefficient. Need carefully read original warped-product papers and conduct thorough priority audit. No claim these are first known counterexamples, although no prior example found in current search.

New actual script /tmp/einstein_schur_conic_audit.py ran successfully: general-dimensional Ricci contraction simplification and fourth-order coefficient; exact positive and Lorentzian IVP fourth derivatives; fifth and sixth derivatives for positive case; independent four-coordinate vertical Hessian/inverse and canonical spray; independent direct four-coordinate Ricci contraction for generic U,Q. All assertions passed. Earlier scratch attempt to extract higher derivatives with Subs did not find solutions; corrected using explicit jet replacement, final computation passed. No numerical integrations, no Lean verification, no elementary closed form found. Existence analytic proof is independent of all earlier PW rigidity calculations and does not inherit their unverified coefficients. Focus next on simpler closed-form examples and extension to more natural domains; prioritize proving/auditing this small result rather than proliferating special hypotheses. Earlier Einstein/PW rigidity projects remain separate. Original manuscript and Lean tree untouched.
