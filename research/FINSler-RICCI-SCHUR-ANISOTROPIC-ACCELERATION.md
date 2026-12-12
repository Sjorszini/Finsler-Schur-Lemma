# Anisotropic translationally invariant evolution: elliptic factorization and stationary-slice rigidity

12 December 2026. Follow-up to COMPACT-INDICATRIX-EVOLUTION, at the author's request to remove rotational symmetry and avoid further finite-jet fitting. We derive an exact global solvability criterion for the angular acceleration equation, and a stationary-slice rigidity theorem. The latter requires no reversibility or rotational symmetry. No new standalone Einstein counterexample or constraint-propagation theorem is obtained. The frozen scalar-majorant construction is unchanged.

## 1. General anisotropic norm and curvature

Use Heefer's conventions: L=F², g_ij=(1/2) barpartial_i barpartial_j L, full spray xddot^i+G^i=0, N_i^j=(1/2) barpartial_i G^j, Ric=R^i_ij y^j. Write x=(t,x²,x³). Assume F is smooth, positive, strongly convex and independent of x²,x³. Its dual norm K=F* has the same properties. In the following, K denotes the dual norm, not a curvature constant. No reversibility is assumed.

Use covectors p=(p_t,p_2,p_3), P=sqrt(p_2²+p_3²), q=p_t/P and theta=arg(p_2+i p_3). On P>0 write K=P k(t,q,theta). Define
    a=k_q, r=k_qq, b=k_qtheta, c=k-q k_q+k_thetatheta,
    D=r c-b².
Strong convexity gives k>0, r>0 and D>0. Indeed at P=1 the Hessian of the degree-one function K has kernel span(p), and its restriction to the complementary pair (partial_(p_t), transverse angular unit vector) is the positive matrix
    M=[[r,b],[b,c]].
The same restriction for a degree-one homogeneous function P h is
    M[h]=[[h_qq,h_qtheta],[h_qtheta,h-q h_q+h_thetatheta]].
At unit speed H=K²/2=1/2, Hamilton's equations give dot t=a, dot q=-k_t, dot theta=0 and P k=1. Thus W=a partial_t-k_t partial_q acts on angular quantities. Both transverse momenta p_A (A=2,3) are conserved.

The screen projections of the translation Jacobi fields are E_A=partial_A-p_A Y, where Y is the unit geodesic velocity. Their Gram matrix is
    B_AB=g_AB-p_A p_B.
It is positive definite on a!=0, since the projections are then a basis of the screen. The dynamical derivative D_tau=dot+N is metric compatible along the geodesic and D_tau Y=0. The canonical spray equation, differentiated vertically and antisymmetrized, gives
    g_ik N_j^k-g_jk N_i^k=partial_j p_i-partial_i p_j.
For transverse i,j the right-hand side vanishes. Since p_A is conserved, D_tau E_A=N_A and is perpendicular to Y. Hence the matrix of D_tau E in the E basis is self-adjoint with respect to B, and equals S=(1/2) B^-1 W B. The Jacobi equation gives
    R:=-Ric/L = W tr S+tr(S²)
       = (1/2) W² log det B+(1/4) tr((B^-1 W B)²).        (1)
We use R for the negative normalized scalar only in this note; Ric is always the two-homogeneous trace in Heefer's convention.

The Gram determinant in the basis (Y,partial_2,partial_3) is a² det g and also det B. At K=1, the dual Hessian J=H_pp=K_p tensor K_p+K K_pp has determinant k^4 D: use the basis (p/P,partial_(p_t),transverse angular unit vector) of determinant of absolute value 1, in which the first component of K_p is k and the remaining Hessian block of K K_pp is k M. Thus
    det B=a²/(k^4 D).                                     (2)
Equations (1)-(2) are used on a!=0; the canonical curvature itself is smooth across the turning set a=0. No claim is made that the separate Gram terms in (1) are individually regular there.

## 2. Exact acceleration operator

At a fixed slice let v=k_t and h=k_tt. Only W² log det B contains second base derivatives. Its h contribution is
    T_k h=(a²/2) delta_h log det B-(a h/2) partial_q log det B,
where delta_h denotes variation of k in direction h. From (2),
    T_k h=a h_q-r h
       -a²/(2D)[c h_qq-2b h_qtheta+r(h-q h_q+h_thetatheta)]
       +a h D_q/(2D).                                    (3)
Thus R=T_k h+Q(k,v), where Q is the part with zero second base derivative. Formula (3) is smooth at the turning set. It agrees with the rotationally symmetric operator from PLANAR-INTEGRAL-EVOLUTION when k,h are independent of theta. At the poles P=0 use intrinsic smooth angular coordinates; the acceleration operator is globally smooth because it is the linear second-base-derivative part of canonical Ricci curvature. Q is quadratic in v and its vertical derivatives (as follows also by the canonical spray formula, which is linear in first base derivatives).

The key identity is the exact factorization
    T_k(a psi)=-a³/2 tr(M^-1 M[psi])
       = -a³/(2D)[c psi_qq-2b psi_qtheta+r(psi-q psi_q+psi_thetatheta)].
                                                               (4)
To verify it, expand M[a psi]. Its terms without psi derivatives equal psi M_q plus a psi in the lower diagonal entry. The first-derivative terms in its trace cancel 2D psi_q (from the first two terms in (3)), except the displayed -q r psi_q. The terms involving M_q cancel the last term of (3). An exact arbitrary-function symbolic check is archived.

## 3. Global interpretation and complete range criterion in dimension three

Let nu=p/|p| lie on the auxiliary Euclidean momentum sphere S². Write f(nu)=K(t,nu), h_s(nu)=partial_t² K(t,nu), and a(nu)=K_{p_t}(t,nu). Here h_s is the restriction of the degree-one homogeneous acceleration P h, not the cylinder function h. The norm is represented by its positive support function f; the symmetric tensor
    B_f=nabla²_S f+f I
is positive definite by strong convexity. For a smooth function psi_s on S² define
    E_f psi_s=tr(B_f^-1(nabla²_S psi_s+psi_s I)).
The homogeneous Hessians descend to the quotient by span(p), so the trace of their relative endomorphism is independent of the complementary basis and of the choice of homogeneous radial representative. Consequently (4) becomes intrinsically
    T_f(a psi_s)=-a³ E_f psi_s/2.                          (5)
Here T_f denotes the same acceleration-to-normalized-curvature operator expressed on the sphere. The identity extends across the axial directions by continuity.

The zero set Sigma={a=0} is a smooth embedded circle, in the cylinder chart given by q=Q(theta). Indeed k_qq>0; k_q tends to the strictly positive axial slope at +infinity and the strictly negative slope at -infinity. The implicit function theorem gives a smooth periodic Q, with no axis on Sigma. A smooth function vanishes on Sigma iff it is divisible by a smoothly (in a neighborhood use a as the normal coordinate, and away from Sigma divide directly).

The elliptic operator E_f is self-adjoint for the positive measure det B_f dOmega. For the proof let C_g=nabla²_S g+g I. This is a Codazzi tensor on the unit sphere: the curvature term from commuting third derivatives is canceled by the derivative of g I. In dimension two cof C_g=(tr C_g)I-C_g, so its divergence is zero. Integration by parts twice gives
    integral u cof B_f:C_v = integral v cof B_f:C_u.
Here : is metric contraction; integrals use ordinary spherical area dOmega. This proves self-adjointness.

Its kernel consists precisely of restrictions of linear functions of p. Here is a short proof, avoiding an assumption about the spectrum of the mixed area operator. If E_f psi_s=0, put C=C_(psi_s). The symmetric matrix B_f^-1/2 C B_f^-1/2 has trace zero, so det C<=0 with equality iff C=0. In dimension two cof C:B_f=cof B_f:C. The same integration-by-parts identity using cof C gives
    integral f det C = (1/2) integral f cof C:C
        = (1/2) integral psi_s cof C:B_f
        = (1/2) integral psi_s cof B_f:C=0.
As f>0, we obtain C=0 everywhere. The equation nabla²_S psi_s+psi_s I=0 along great circles implies psi_s=ell dot nu for a constant ell in R³ (match its value and two gradient components at one point). Conversely these linear functions are in the kernel.

**Exact range criterion.** Given a smooth angular source S(nu), seek a globally smooth acceleration solving T_f h_s=S. At Sigma, equation (3) gives T_k h=-r h, with r>0. (On the sphere h_s=P h, where P>0 on Sigma.) Hence the value of the acceleration there is uniquely fixed by the source: in cylinder coordinates h|_Sigma=-S/r. Extend this value to an arbitrary smooth h_* on the sphere (using the homogeneous conversion). Then:

1. S-T_f h_* must vanish to order three along Sigma. Its value already vanishes; its first and second normal derivatives give two compatibility conditions, each a function on the turning circle.
2. If (1) holds, set J=-2(S-T_f h_*)/a³, smoothly on the entire sphere. Require
    integral_S² J(nu) nu_i det B_f(nu) dOmega=0,  i=t,2,3.    (6)

These conditions are necessary and sufficient. Indeed h_s=h_*+a psi_s by the division property. Formula (5) reduces the equation to the uniformly elliptic E_f psi_s=J on the compact sphere. The ordinary self-adjoint elliptic Fredholm alternative and smooth elliptic regularity give a solution exactly under (6). The ambiguity is a psi_s in the three-dimensional kernel described above. The two conditions and moment equations are independent of the chosen extension: two extensions differ by a smooth multiple of a, so their T difference vanishes cubically, and the change in J lies in the range of E_f. For real analytic data, analytic elliptic regularity applies to the resulting smooth solution; this criterion is not an existence theorem for a time evolution.

These kernel directions are precisely longitudinal reparametrizations and transverse coordinate shears depending on t. In particular T_f h_s=0 implies h_s=a (ell dot nu). No additional homogeneous kernel is hidden at the turning set, because a smooth homogeneous solution vanishes there and divides by a.

The Euclidean slice gives a particularly transparent example. Use z=nu_t in [-1,1] and theta for the other angle. With h_s=H(z,theta),
    T H=z H_z-z²/2[(1-z²)H_zz+H_thetatheta/(1-z²)]-(1+z²)H,
    T(z psi)=-z³(Delta_S²+2)psi/2.                         (7)
Writing S=S0(theta)+z S1(theta)+z² S2(theta)+..., the local conditions reduce to
    S1=0,  S2=S0+(1/2) partial_theta² S0.
This follows by direct Taylor expansion; H0=-S0 while H1,H2 do not enter these conditions. The remaining global conditions are orthogonality to the three first spherical harmonics as in (6). In the reversible rotationally symmetric case the local odd condition and two transverse moments are automatic, leaving the two familiar scalar conditions. More angular freedom does not simply enlarge the range of the acceleration operator; it also enlarges the set of constraints. For the Einstein source S=-lambda-Q(k,v), the present result does NOT show that these constraints fail to propagate for all nonstationary data.

## 4. A general stationary-slice obstruction (no symmetry assumptions)

**Proposition.** Suppose a smooth strongly convex positive full-slit metric in dimension three depends on only t. If partial_t K is zero for all p at a slice, and Ric=lambda(t)L on that slice, then lambda=0 there. No reversibility assumption. More generally, at an arbitrary strongly convex dual norm f, the acceleration operator T_f cannot take a nonzero constant value on the sphere.

Proof of the stronger statement. Work at the fixed slice. Write the turning circle as q=Q(theta) and use u=q-Q(theta). Use k,h now as functions of u,theta (the turning curve is frozen, not varied with h). Set
    j=Q+Q_thetatheta,
    k=f0(theta)+r0(theta) u²/2+d(theta) u³/6+e(theta) u⁴/24+O(u⁵).
Here f0>0 and r0>0. In the shifted coordinates replace the Hessian block entries by
    r=k_uu, b=k_utheta, c=k-(u+j) k_u+k_thetatheta.
Indeed under the complementary-basis change the old mixed entry is b-Q_theta r and the old lower entry is c-2Q_theta b+Q_theta² r. The determinant and relative trace are unchanged; use (3) with q derivatives replaced by u derivatives and q in M[h] replaced by u+j. At u=0, b=0 and c0=f0+f0_thetatheta>0.

Suppose T h=S is a nonzero constant. The zeroth coefficient gives h0=-S/r0, which never vanishes. By (4), any difference h-h0 divisible by a=k_u gives a T difference divisible by u³. Thus for the following coefficient test it suffices to set h=h0(theta), independent of u. Expand (3). The coefficient of u is
    [T h]_1= -h0/2 * (d+j r0²/c0).
Its vanishing forces d=-j r0²/c0. After this substitution the coefficient of u² is
    [T h]_2= -(2 r0² h0+r0² h0_thetatheta
                  -r0 r0_thetatheta h0+2(r0_theta)² h0)/(2c0).
Inserting h0=-S/r0 yields
    [T h]_2= (S/c0)[r0-r0_thetatheta+2(r0_theta)²/r0].
At a maximum of the positive periodic function r0 the bracket is strictly positive. This contradicts [T h]_2=0. All displayed coefficients were verified symbolically for arbitrary f0,r0,d,e,j,h0. The cubic and quartic angular jets of k cancel after the first compatibility condition; no assumption of reflection symmetry is used. Therefore a constant in the range must be zero.

At a stationary slice v=0, Q(k,v)=0, so the Einstein equation would require T h=-lambda. The preceding argument proves lambda=0. QED.

## 5. Analytic stationary-slice rigidity

**Theorem.** Let K be real analytic in t and in all nonzero momenta on a neighborhood of a slice, positive and strongly convex. Suppose the Legendre dual primal F is Einstein on the neighborhood, depends only on t, and K_t=0 at the slice for all momenta. Then F is locally Minkowskian near that slice (after a local change of base coordinates), hence lambda=0 there. The conclusion also holds if the initial K_t is a pure coordinate-gauge direction a times a linear form in p.

Proof. First fix the coordinate freedom analytically. Choose three linearly independent constant covectors p^(i) near the positive longitudinal pole with a(p^(i))!=0 at t=0. Solve for the longitudinal components r_i(t) from
    K(t,r_i(t),p_A^(i))=K(0,p^(i)),   r_i(0)=p_t^(i).
This is a scalar analytic implicit function theorem for each i, since a!=0. Choose analytic functions T(t), B^A(t), zero initially, by solving
    T'(t) p_t^(i)+(B^A)'(t) p_A^(i)=r_i(t)
as an invertible linear system for their derivatives and integrating. At zero T'=1, B'=0. Under the local coordinate change
    new longitudinal coordinate tau=T(t),
    new transverse coordinates X^A=x^A+B^A(t),
the old momenta are p_old_t=T' p_new_tau+B'^A p_new_A, p_old_A=p_new_A, by the covector transformation law. The new dual norm is still translationally invariant and satisfies the three exact normalizations
    K_new(tau,p^(i))=K(0,p^(i)).
Since K_t=0 originally, r_i'(0)=0, hence T''(0)=B''(0)=0 and the new norm is stationary at tau=0 too. For the pure gauge variant, K_t=a(ell dot p) initially; the normalization instead gives T''=-ell_t, B''=-ell_A, canceling the entire first derivative. The Einstein condition is invariant under the coordinate change.

Rename tau as t. Suppose there is a first nonzero t derivative of order m>=2 of the normalized norm, as an angular function; lower positive-order derivatives vanish. Differentiate the Einstein equation R=T_k k_tt+Q(k,k_t)=-lambda exactly m-2 times at the slice. Every derivative of the coefficients multiplying a lower-order k derivative vanishes or multiplies a zero derivative; Q is quadratic in first base derivatives and contributes zero. The result is
    T_f (partial_t^m K)|_sphere = -lambda^(m-2)(0),
a constant angular source. Section 4 forces this constant to be zero. Section 3 then forces partial_t^m K=a(ell dot p). But the three exact normalizations imply that it vanishes at the three linearly independent covectors with nonzero a, so ell=0. Contradiction.

Thus all positive-order base derivatives of the analytic normalized norm vanish at the slice. Analyticity gives independence of t on a common small neighborhood (use compactness of the covector unit sphere); the norm is already independent of the two transverse coordinates. Therefore its canonical spray vanishes in these coordinates and it is locally Minkowskian. The proof does not need analyticity of the original coordinate gauge beyond the stated local analytic hypotheses. For merely smooth norms the same induction in the normalized coordinates shows flatness in t of every derivative of positive order at the slice, not local constancy; no smooth unique continuation claim. QED.

## 6. Reproduction and limitations

Executed exact SymPy checks of:
- the arbitrary anisotropic jet factorization (4);
- the Euclidean compact expression (7) and Laplacian factorization;
- both general moving-turning-curve coefficients in section 4, including cancellation after d=-j r0²/c0;
- an independent direct Hamiltonian coordinate check at a stationary slice, for
    K=|p|+(p_t p_2+2p_2 p_3)/(20|p|)+p_t/10,
    K_tt=|p|+(p_t p_3-p_2²)/(7|p|)+p_2/8,
    p=(3/4,1,0).
The last check computes J=H_pp and y=H_p, H=K²/2; at the stationary slice G=N=0 and G_t=J e_t H_tt-y^t (H_tt)_p. Compute Ric=(G_t)^t-y^t tr((G_t)_p J^-1)/2 independently and divide by K². It agrees exactly with -T h, printing Ric/L approximately 1.6037688653185738. This is a test of the linear acceleration formula, not an Einstein metric. The first symbolic assertion initially used expand on a rational expression and failed to cancel its denominator; using exact cancel proves the identity. The coordinate test initially passed an empty derivative list to SymPy; explicitly handling derivative order zero fixes it. Neither was a mathematical change.

See scripts/schur_anisotropic_acceleration_audit.py. The operator identities and stationary obstruction are mathematical proofs; the range criterion invokes standard compact elliptic Fredholm theory, not a regular Banach ODE in time. No independent review or priority search. The main open point is nonstationary constraint-preserving evolution; neither the range criterion nor the stationary rigidity theorem excludes it. In particular the previously recorded admissible nonstationary finite jets do not contradict these results.

Research recommendation: do not continue fitting more initial jets or adding more polynomial angular modes in this class. If pursuing a genuinely simpler construction, one could either (i) find an exact special nonstationary evolution in which the turning-circle constraints and the three moments are identities, or (ii) permit dependence on a second base coordinate, where the simultaneous degeneracy from a single vanishing longitudinal velocity no longer describes the principal symbol. The latter is a different PDE problem and has not been shown to admit a simpler convergence proof. The frozen spherical scalar recursion remains the preferred established counterexample.
