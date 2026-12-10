# Ricci–Schur: full-slit obstructions and an elementary one-ray counterexample

10 December 2026. Author asks to extend the conic counterexamples to the full slit tangent bundle. We have NOT solved the full-slit Ricci–Schur problem. New results: arbitrary-signature no-go theorem for the exponential conformal construction, an elementary positive-definite example in dimension five regular in every direction except one ray, exact reduction and near-round obstruction for the more flexible conformal ansatz, and an independent linearized obstruction in the cohomogeneity-one problem. No PW equation imposed. Original Einstein–Killing manuscript and Lean tree unchanged.

## 1. Full-slit exponential conformal no-go in arbitrary signature

Let L0(y) be smooth, positively two-homogeneous, with everywhere nondegenerate half-Hessian g0 on R^n\0, n>=3 (arbitrary signature; L0 may vanish). Let b be any fixed nonzero covector, t=b(x). Put L=exp(2t)L0. If Ric_L=lambda(x)L on the full slit, necessarily lambda=0.

Proof: canonical spray in convention xddot+2G=0 is G1=a y-(L0/2)g0^-1 b, a=b(y); G independent of x. The Legendre map J(y)=g0(y,.) is smooth, nowhere zero, positively one-homogeneous, derivative g0 invertible. It induces a local diffeomorphism of direction spheres: its derivative maps radial direction onto radial direction, and the induced quotient derivative is invertible. Its image is open and closed by compactness, hence all of the sphere. Scaling then makes J onto all nonzero covectors. (In n>=3 the sphere covering is in fact a diffeomorphism, but surjectivity suffices.) Choose y* with J(y*)=b. At this direction a=L0, g0^-1 b=y*, and G1=a y*/2. Vertical derivative of g0^-1 b vanishes there because the Cartan tensor annihilates y*. Differentiating G1 gives N=∂y G1=a Id at y*. Since div G1 is degree one,
 Ric=2 G1·∂y div G1-tr(N²)=a div G1-n a²=0.
If a!=0, Einstein equation implies lambda=0. If a=0, both G1 and N vanish, so Ric and its first vertical derivative vanish at y*. But d_y L=2 exp(2t)b!=0, so differentiated Einstein equation again yields lambda=0. This rules out extension of ALL previous exponential examples to full slit, not merely the rotationally symmetric ones. The statement even works in n=2; focus on n>=3.

Generalization: L=exp(2 sigma(t)) L0, t=b(x), arbitrary smooth sigma. Spray G=sigma' G1 and
 Ric_L=sigma'^2 R+sigma'' S,
 R=2G1·∂y div G1-tr((∂yG1)^2),
 S=2b(G1)-a div G1.
At J(y*)=b, R=0 and S=-(n-1)L0(y*)². Therefore a full-slit Einstein metric of this form with nonzero lambda must satisfy
 lambda(t)=-(n-1) exp(-2sigma) sigma'' L0(y*).
At J(y_-)=-b the same identity holds with L0(y_-). In particular L0(y*)=L0(y_-) if lambda!=0. A null Legendre direction forces lambda=0 even for arbitrary sigma, since R,S and their first vertical derivatives vanish there. This is a geometric necessary condition on asymmetric Minkowski norms. No assumption of positive signature needed. It also shows sigma''=0 at a point forces lambda=0 there.

## 2. Elementary critical Randers example: entire slit except ONE ray

Take n=5, x=(t,X), y=(a,w) with w∈R^4. Define
 F0=(sqrt(a²+2|w|²)+a)/2, L0=F0², L=exp(2 sigma(t)) L0.
Here sigma is arbitrary smooth, and the exact equation is
 Ric_L=-4 sigma'' L0 = -4 sigma'' exp(-2sigma) L.
For example sigma=log t on t>0 gives L=t²(sqrt(a²+2|w|²)+a)²/4, lambda=4/t^4, everywhere nonconstant.
Alternatively sigma=t²/2 gives global base R^5, lambda=-4 exp(-t²) nonconstant. By solving sigma''=-(lambda(t)/4)exp(2sigma) as a regular scalar ODE, any prescribed smooth function of t (even with zeros) is locally realizable as the Einstein coefficient in this one-ray-excluded class. For smooth lambda(x) with d lambda!=0, use lambda itself as a local coordinate t to get a corresponding metric; for general functions with critical points this coordinate argument is not applicable.

Regularity: F0=alpha+beta with alpha=sqrt(a²+2r²)/2 a Euclidean norm and beta=a/2 of alpha-dual norm 1. Thus F0>0 except r=0,a<0. At any positive direction,
 g0=d_y F0⊗d_y F0+F0 Hess_y alpha.
Hess alpha positive semidefinite with kernel span(y); dF0(y)=F0>0, so g0 positive definite. At the single negative axial ray F0=0,dF0=0, hence g0=0. L0 itself is smooth on all nonzero velocities (including the negative ray), but not a regular Finsler Lagrangian there. This domain is all slit minus one ray per fiber (open conic, not convex). The canonical spray also extends smoothly across that ray as a formula; it is not canonically determined there since g0 is degenerate. The extended Ricci identity is not a full-slit regular counterexample. This is a singular/critical Randers metric, not a regular Randers metric, so ordinary Einstein-Randers Schur theorem does not apply.

Derivation in general n. Use previous rotational reduction with z=r/a on a>0, p=(sqrt(1+2z²)+1)²/4, L0=a²p. With W=2pp''-(p')², U=1-pp''/W, H=pp'/W, Q=zU+H, one gets
 U=sqrt(1+2z²)/2-z², H=z/2+z³.
G1^0=a² U, G1^sp=a² Q w/r. In signed coordinate form these are
 G1^0=a F0-(a²+2r²)/2, G1^sp=F0 w.
They are smooth on full slit. The formula agrees with canonical spray where g0 invertible, on a>0 by block inversion and on all other regular directions by analytic continuation (or direct 5D Hessian calculation below).
The exact general-dimensional curvature formula is
 Ric_L = -(n-1) sigma'' F0² + (n-5)/2 (sigma''-sigma'^2) r².
Indeed R/a²=(n-1)(U²+2H U')+2H H''-H'^2+2(n-2)HH'/z-3(n-2)H²/z²=(5-n)z²/2.
S/a²=2U-[2U-zU'+Q'+(n-2)Q/z]=-(n-1)U-H'-(n-2)H/z=-(n-1)p+(n-5)z²/2.
Thus n=5 exactly cancels the obstruction and allows arbitrary sigma. In other dimensions the same critical Randers conformal class is Einstein iff sigma''=sigma'^2 (since r² and F0² not proportional), hence its Einstein coefficient is constant. Formula in all dimensions verified symbolically. Direct 5-coordinate canonical spray verified via Hessian multiplication at arbitrary signed a and r>0 before restriction; Ricci trace computed from full five-coordinate derivatives and evaluated on a radial representative, spatial rotations cover all r>0. Degeneration at negative axis checked directly. No reliance on earlier PW calculations.

## 3. More flexible rotational full-slit boundary-value problem

For any positive-definite rotationally symmetric L0=a² p(z), z=r/a>0 on a>0, and L=exp(2sigma(t))L0, the exact equation is
 sigma'^2 R[p]+sigma'' S[p]=lambda(t) exp(2sigma) p,
 S[p]=-(n-1)U-H'-(n-2)H/z.
At the positive axial direction smoothness and positivity imply p(z)=p0+p2 z²+O(z^4), p0,p2>0; R→0 and S→-(n-1). By constant scaling and rescaling spatial coordinates normalize p0=p2=1 on this half. Then lambda=-(n-1) sigma'' exp(-2sigma). Wherever sigma'!=0, set k=sigma''/sigma'^2, and the angular equation is
 R[p]+k(S[p]+(n-1)p)=0.
If k constant, sigma''=k sigma'^2 gives sigma=-(1/k)log|k t+C|+C' for k!=0, and lambda is nonconstant exactly when k!=1 (and k!=0, sigma'!=0). If k varies, two different k values imply R=0 and S=-(n-1)p separately. This more flexible class is not ruled out in all dimensions by the exponential theorem; it is an actual boundary-value problem.

Regularity on the full slit requires smoothness at BOTH axial directions and across a=0. For a>0 near the equator use v=a/r=1/z, P(v)=v²p(1/v), then L0=r²P(v). Full-slit regularity requires smooth positive P on a neighborhood of v=0 and positive definite fundamental tensor. To obtain an even-in-a metric, additionally P'(0)=P'''(0)=0 (and all odd derivatives vanish); evenness is optional, not part of the full-slit problem. In fact the ODE is regular there for a regular positive-definite solution: coefficient of p'''' in R is -4p³ p'^2/W³, and the coefficient of P'''' after dividing Ric by r² is -4 v^8 p³ p'^2/W³, which tends to -16P(0)^5/W(0)^3, nonzero. Here W in reciprocal coordinates is determinant expression 2PP''-P'^2 (check by transforming the Hessian block; direct algebra gives same). Thus the true difficulty is satisfying global positivity and both axial smoothness conditions, not a local singularity at the equator.

New near-round obstruction: smooth at positive axis with p0=p2=1 gives p=1+z²+c4 z^4+c6 z^6+... . Coefficient of z² in angular equation is exactly
 (k-1)[2(n+1)c4+n-2].
Hence if k!=1, c4=-(n-2)/(2(n+1)). Nonconstant Einstein coefficients in this conformal class cannot be obtained by arbitrarily small C^4 perturbations of the normalized Euclidean norm. This is local at one direction and does not settle far-from-round norms. At k=3 the coefficient of z^4, after c4 imposed, is 3(n-5)(n-2)(n-1)/(2(n+1)^2), independent of c6. Thus k=3 impossible for n>=3 other than 5. More generally the first appearance of a coefficient c_m z^m (even m>=4) is at z^(m-2), with linear factor
 m(m-2)(n+m-3)(k-m+3)/4.
Proof: variation δp=c_m z^m changes U by O(z^m), and H by -m(m-2)c_m z^(m-1)/4+O(z^(m+1)); substitute H=z/2+O(z³) into R,S. This gives recursive uniqueness of even Taylor coefficients whenever k is not a positive odd integer. In n=5, the critical Randers profile solves the angular equation for all k. Thus for n=5 and nonresonant k, a profile analytic at each axial direction must agree with the critical Randers profile on each half (after normalization). Continue by ordinary ODE uniqueness on a>0 and a<0; positive definite implies p,p',W>0 for z>0. The positive half has positive derivative of L0 in a at the equator, while the negative half has negative derivative; independent positive scaling of p2 on the two halves cannot fix the mismatch. Hence no analytic full-slit solution in this n=5 nonresonant rotational conformal class. Positive odd k>=3 resonances remain open in dimension 5, k=1 gives constant lambda. If k varies over an interval, one may select a nonresonant value, so same obstruction in this n=5 analytic class. This Taylor argument does not prove uniqueness for merely smooth profiles flat to infinite order at axis. No numerical BVP solution obtained. Several simple elementary trial profiles (square root of quartic, one-pole rational p) did not yield an exact full-slit example; rational scan timed out before finishing, so do not claim a complete classification of rational ansatz.

## 4. Linearized obstruction for all one-coordinate full-slit perturbations of Euclidean metric

Independent calculation, not assuming rotational symmetry or conformal form. Let L_epsilon(t,y)=|y|²+epsilon h(t,y)+O(epsilon²) smooth two-homogeneous for all y!=0, x dependence only t. First-order Einstein equation around Euclidean metric is Ric1=lambda1(t)|y|². With a=y^0, w=remaining velocities, set u=h_tt. Canonical spray variation is G1=(a grad_y h_t - e0 h_t)/4, div_y G1=a Δ_y h_t/4. Hence
 Ric1=P u=(a/2) ∂_a u-u/2-(a²/4) Δ_y u.
At a=0,w!=0, P u=-u/2, ∂_a² P u=-(1/2)Δ_w u=Δ_w P u on that plane. Therefore Ric1=lambda1 |y|² implies 2lambda1=2(n-1)lambda1, hence lambda1=0 for n>=3. This rules out first-order counterexamples even if the angular norm is allowed to vary with t and is not rotationally symmetric. Kernel characterization: P u=0 implies u=0 on a=0, so u/a extends smoothly to all slit, positively one-homogeneous; P u=-a³ Δ_y(u/a)/4 off a=0. Thus u/a harmonic on all slit by continuity, and a smooth degree-one homogeneous harmonic function on R^n\0 is linear by spherical harmonics (or removable singularity at origin). So u=a times a linear form in y. Equivalently h_tt quadratic of this pure-gauge type. This is ONLY a linearization; it does not rule out nonlinear counterexamples or families whose nonzero Einstein coefficient starts at higher order.

## 5. Literature, computation, and next directions

Current literature search: Villaseñor arXiv:2304.08933 (Ricci-Schur open; standard positive-definite full-slit vs conic distinction); Tang and Yu arXiv:1705.11111, sections 4,5,10, discusses critical/singular Randers with norm of beta=1 and characterizes constant Ricci curvature, but no nonconstant coefficient example of this form was located in the inspected text. Their Theorem 5.1 assumes constant Ricci coefficient, so does not contradict our example. Search of Finsler warped product and conformally flat weak Einstein literature; no priority claim. MDPI 11(10),2361 page was inaccessible when attempting full text. Need broader search especially singular Randers and warped product papers; explicit critical Randers example may be a special case of known more general formulas.

Actual /tmp/einstein_full_slit_audit.py ran successfully: exact symbolic R,S in general dimension for explicit example, direct five-coordinate Hessian/spray/curvature at arbitrary signed a and radial positive b (by rotation covers general velocities), zero Hessian on excluded ray, exact Taylor coefficient z² and k=3 resonance. Additional scratch symbolic calculations for angular linearization and rational trial profiles performed; no successful global BVP integration. No Lean verification. Analytic Legendre argument and general conformal/linearized obstruction proved directly above. Current best counterexample has one missing ray, L and spray smoothly extend, but fundamental tensor vanishes on ray; cannot call it a regular full-slit metric. Next: consider nonconformal norms depending on t, examine full-slit Ricci-Schur at higher perturbative orders or on non-flat backgrounds, and consider indefinite signature with nonseparable angular dependence. Avoid spending excessive time on increasingly special profile hypotheses; prioritize either a clean full-slit counterexample or a general geometric obstruction. Original manuscript and Lean tree unchanged.
