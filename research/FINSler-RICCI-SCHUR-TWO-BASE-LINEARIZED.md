# Two varying base coordinates: linear rigidity and a resonant Minkowski background

12 December 2026. Follow-up to [anisotropic acceleration](FINSler-RICCI-SCHUR-ANISOTROPIC-ACCELERATION.md), following the author's request for a simple ODE/PDE existence proof with one translation symmetry. **New positive result:** an analytic full-slit solution of the linearized Einstein equation with nonconstant coefficient, around an explicit non-Euclidean Minkowski norm. It is an identity on the whole base neighborhood and all nonzero directions, not just at a single slice. It is not a nonlinear Einstein metric. A general nonlinear existence theorem remains open.

Use Heefer's conventions throughout: L=F², g_ij=barpartial_i barpartial_j L/2, full spray xddot^i+G^i=0, N_i^j=barpartial_i G^j/2, Ric=R^i_ij y^j. The Einstein equation is Ric=lambda(x)L. Let x=(x¹,x²,x³), with translation invariance in x³. Capital indices A,B range over 1,2.

## 1. Why the straightforward time evolution still fails

At a fixed base point, choose a base normal covector xi in the span of dx¹,dx². Regard the pure second derivative of the dual norm in this direction as unknown, with all other second derivatives and lower jets fixed. Its coefficient in the negative normalized Ricci scalar is exactly the operator T_f of the previous anisotropic calculation, with a=xi_i K_{p_i}, K=F*. Indeed the Ricci expression is linear in second base derivatives and quadratic in first base derivatives, so the pure-normal coefficient is the same as if all other base derivatives vanished. On the auxiliary momentum sphere,
    T_f(a psi)= -a³ tr[(nabla²_S f+f I)^(-1)(nabla²_S psi+psi I)]/2.
The factorization and turning-circle compatibility conditions do not disappear by allowing an additional base coordinate. Thus solving for the normal acceleration as an unrestricted angular function is still not an ordinary Banach-space ODE or a direct application of a noncharacteristic Cauchy--Kowalevski theorem in a single base coordinate. This is not a nonexistence proof: mixed and tangential base derivatives can supply terms in the missing range. Below we investigate precisely this possibility.

## 2. Euclidean linearized rigidity, without angular symmetry

Let L_epsilon=|y|²+epsilon l(x,y)+O(epsilon²) be a smooth variation, with l independent of x³ and positively two-homogeneous. All derivatives in the following identity are at the Euclidean background. Write D_y=y^A partial_A and Delta_x=partial_1²+partial_2². The full spray variation is
    delta G^i=(y^A partial_A barpartial_i l-partial_i l)/2.
Consequently
    delta Ric = D_y partial_A barpartial_A l/2
                -Delta_x l/2-D_y² Delta_y l/4.             (1)
Suppose delta Ric=mu(x)|y|². No symmetry of l in y is assumed. Expand at the positive translation axis, using y³=1, z=(y¹,y²):
    l(x,z,1)=a(x)+b_A(x) z^A+c_AB(x) z^A z^B+O(|z|³),
with c symmetric. Homogeneity gives Delta_y l(x,0,0,1)=2a+2 tr c. The constant term of (1) is
    mu=-Delta_x a/2.
The coefficient of z^A z^B is
    Rlin_AB(c)-partial_A partial_B a/2,
where
    Rlin_AB(c)=(partial_A partial_C c_CB+partial_B partial_C c_CA
                    -Delta_x c_AB-partial_A partial_B tr c)/2.
This is the linearized two-dimensional Riemannian Ricci tensor of the variation c. It is pure trace, by the two-dimensional identity Ric_AB=K g_AB and flatness of the background. The desired quadratic coefficient is mu delta_AB, hence the trace-free part of Hess_x a vanishes:
    partial_1 partial_2 a=0, partial_1² a=partial_2² a.
By differentiating these equalities their common second derivative is constant on a connected local base patch. Therefore mu is constant.

This excludes a nonconstant Einstein coefficient at first order in *any* translation-invariant perturbation of Euclidean space, not just the O(2)-invariant angular ansatz. It generalizes to two varying coordinates and n-2 translations in every n>=3: expand in z=y^A at any fixed nonzero translation velocity w, replacing a(x) by a(x,w); the quadratic coefficient is Rlin_AB(c)-partial_A partial_B Delta_w a/4, while -Delta_x a/2=mu |w|². Thus Hess_x(Delta_w a) is pure trace and its Laplacian is constant in x. Applying Delta_w to the constant-term equation gives constancy of mu (since Delta_w |w|²=2(n-2)). It says nothing about a higher-order nonlinear variation or a non-Euclidean Minkowski background.

## 3. The exceptional quartic jet

Now let the background L0 be an axisymmetric Minkowski norm, normalized at the positive translation axis by
    L0(z,1)=1+|z|²+eta |z|^4+O(|z|^6).
The linearized spray is as in (1), but with its right-hand vector multiplied by g0^-1 before taking the curvature trace. In this chart,
    g0^AB=delta_AB-eta(2|z|² delta_AB+4 z^A z^B)+O(|z|^4),
    g0^A3=O(|z|³), g0^33=1+O(|z|^4).
Therefore the additional quadratic term of delta G^A, relative to the Euclidean background, is
    eta (|z|² partial_A a+2 z^A z^B partial_B a).
Its contribution to delta Ric is
    eta |z|² Delta_x a-2 eta z^A z^B partial_A partial_B a,
using div_x delta G - D_y div_y delta G/2. Thus the trace-free quadratic coefficient of the linearized Einstein equation is
    -(1/2+2 eta) (Hess_x a)^TF.
For every eta except -1/4 the preceding argument again forces mu constant. At eta=-1/4 this local obstruction disappears. The scalar part instead requires Rlin_AB(c)=(mu/2) delta_AB; this does not force mu constant. This observation alone does not solve the full angular equation.

An explicit strongly convex background realizing the exceptional jet is
    v=(y¹)²+(y²)², c=(y³)²,
    P=c²+2cv+v²/2,
    L0=sqrt(P), F0=P^(1/4).
At y³=1, L0=1+v-v²/4+O(v³). For convexity use y³!=0, s=|y_perp|/|y³|, f(s)=(1+2s²+s⁴/2)^(1/4). Put p(s)=1+2s²+s⁴/2. Then
    4 p p''-3 p'^2 = 8(s⁴+s²+2)>0,
so f''>0; f'/s>0 for s>0, with positive limit at zero. These are precisely the two angular eigenvalues of the degree-one Hessian up to positive factors; its radial kernel is span(y). At y³=0 use the reciprocal chart F0=|y_perp|(1/2+2z²+z⁴)^(1/4), z=y³/|y_perp|; the second derivative in z is positive at zero and the transverse angular derivative is positive. Thus the fundamental tensor is positive definite on the entire real slit. All these functions are real analytic there. In particular this is a regular, non-Euclidean Minkowski background, not a conic metric.

## 4. An exact full-slit linearized counterexample

**Theorem (linearized only).** There is an explicit real analytic two-homogeneous l, depending only on x¹,x², for which the variation L_epsilon=L0+epsilon l is strongly convex and positive on a common small base ball and the whole slit for sufficiently small |epsilon|, and
    (d/d epsilon)|_0 Ric(L_epsilon)=|x_perp|² L0.
Equivalently Ric(L_epsilon)/L_epsilon=epsilon |x_perp|²+O(epsilon²), locally uniformly in directions. This is a linearized solution on a base neighborhood, with a genuinely nonconstant first variation of the Einstein coefficient. It is not an exact Einstein counterexample for epsilon!=0.

Define
    u=(x¹)²+(x²)², b=x¹ y¹+x² y², r²=v+c,
    t=c/r²,
    l=r² u² A(t)+u b² B(t)+b⁴ C(t)/r²,
where A,B,C are polynomials of degrees 12,11,10. Their rational coefficients are in [schur_two_base_linearized.py](scripts/schur_two_base_linearized.py). The reproduction script derives the linear differential operator, finds these polynomials by one exact rational coefficient solve (36 unknowns), and verifies the identity in the rational function field in t. No numerical fitting or finite Taylor matching is used. Alternatively the independent Cartesian check in [schur_two_base_coordinate_audit.py](scripts/schur_two_base_coordinate_audit.py) uses the explicit coefficients. Both scripts are intended to be reproducible with SymPy alone. For instance A(1)=-1/8 as required by the axial equation -Delta_x(u² A(1))/2=u.

Here is the full differential reduction, including a way to reproduce the result without the original script. Write
    g0^AB/L0=a0 delta_AB+b0 y^A y^B, g0^A3/L0=c0 y^A y³,
    g0^33/L0=d0.
These coefficients are rational functions of v,c obtained by inverting
    P g0/L0=P_yy/4-P_y tensor P_y/(8P).
Explicitly, with E=4c⁴+10c³v+8c²v²+5cv³+v⁴,
    a0=2/(2c+v),
    b0=8c²(c+v)/[(2c+v)E],
    c0=-4cv/E,
    d0=(4c³+6c²v+6cv²+v³)/E.
For an invariant l(u,b,v,c), define D_x=2b partial_u+v partial_b and
    X=D_x l_b-2 l_u, Y=2D_x l_v, Z=2D_x l_c.
Then delta G/L0 has components
    delta G^A/L0=x^A g_X+y^A g_Y, delta G³/L0=y³ g_Z,
where
    g_X=a0 X/2,
    g_Y=[a0 Y+b0(bX+vY)+c0 cZ]/2,
    g_Z=[c0(bX+vY)+d0 Z]/2.
For any reduced scalar g put
    D_v g=partial_v g+(P_v/2P)g, D_c g=partial_c g+(P_c/2P)g.
Compute
    J=u partial_b g_X+2b D_v g_X
         +2g_Y+b partial_b g_Y+2v D_v g_Y+g_Z+2c D_c g_Z.
Here J=(div_y delta G)/L0. The normalized curvature variation is
    delta Ric/L0=2g_X+2u partial_u g_X+b partial_b g_X
                       +D_x g_Y-D_x J/2.                 (2)
This uses only the canonical spray, not a special curvature formula. Substituting l and restricting by homogeneity to r²=1 gives
    delta Ric/L0=u R1(t)+b² R2(t),
with R1,R2 linear ODE expressions in A,B,C through second angular derivatives. The exact solution gives R1=1, R2=0 in Q(t), so (2) holds for all real t and then, by continuity and homogeneity, all nonzero velocities including both axes. Positivity, analyticity and uniform strong convexity of L_epsilon for small epsilon follow by continuity and compactness of the unit direction sphere on a bounded base ball.

An independent direct Cartesian calculation used fourth-order local polynomial jets of l and P, solved the canonical linearized spray through second order by the matrix P g0/L0, and evaluated div_x delta G/L0-D_y(div_y delta G/L0)/2. Six exact sample checks:
    x=(1,2), y=(2,1,3): 5
    x=(1/3,-1/4), y=(1,1,-1): 25/144
    x=(2,1), y=(0,0,1): 5
    x=(1/2,1), y=(1,0,0): 5/4
    x=(0,2), y=(0,1,2): 4
    x=(0,0), y=(1,1,1): 0
Every value is delta Ric/L0 and equals u exactly. The arbitrary-angle rational identity, rather than these six samples, proves the theorem.

For perspective, in the Euclidean case the same quartic-base invariant ansatz cannot have a solution even for arbitrary smooth angular profiles: this follows already from section 2. At the exceptional background, the reduced operator has R1(1)=-8 A(1) and R2(1)=0 identically. Thus a source with nonzero R2(1) is outside the linearized range. In particular a standard unrestricted implicit function theorem for the curvature residual cannot be asserted even here. A nonlinear construction must arrange the corresponding constraints and control a right inverse on an appropriate constrained function space, or exploit additional geometry. The success above is evidence that the extra base-coordinate freedom matters, not proof that the nonlinear constraint propagates.

## 5. Separate exact obstruction: planar conformal fixed-shape norms

We also tested the very simple full-slit ansatz, with no reversibility assumption,
    F*(x,p)=exp(-sigma(x¹,x²)) P0 k(q),
    P0=sqrt(p_1²+p_2²), q=p_3/P0.
Here k is fixed in x, smooth, positive, strongly convex and full-slit regular. This class allows arbitrary base functions sigma(x¹,x²), and arbitrary nonreversible angular shape around the translation axis. It does NOT allow varying angular shape.

**Proposition.** If the Legendre dual primal metric is Einstein, then its coefficient is constant. In fact if sigma is nonconstant anywhere, the fixed Minkowski norm must be Riemannian.

Proof in detail. Define zeta=k_q, U=k k_qq, m=k-q zeta, V=qU/m, D=U_zeta, E=D_zeta. Strong convexity gives U>0, m>0 for finite q, and zeta increases strictly. The exact identities
    V_zeta=1+V(D+zeta+V)/U, k_zeta/k=zeta/U
follow by differentiating the definitions. Put Z=U+V zeta>0. At an angular covector with P0>0, let e be its unit planar momentum direction and e_perp the perpendicular direction. At each base point put g=d sigma, S=Hess sigma in the Euclidean plane. Direct canonical curvature gives
    Ric/L = exp(-2sigma) k² [ H1 S(e,e)+H2 S(e_perp,e_perp)
                                   +G1 g(e)²+G2 g(e_perp)² ],
where the dimensionless coefficient functions are
    H1=-U(D V+4U+V²+3V zeta)/(2 Z²),
    H2=-U/Z,
    G1=V²(-D²-2DV-2D zeta+2EU-3V²-2V zeta+zeta²)/(4 Z²),
    G2=-(D V+2U+V zeta+zeta²)/(2 Z).                       (3)
For a derivation set h=P0² k²/2, J=h_pp, Y=h_p, I_i=partial_(p_i) log det J at sigma=0. The full spray is G=2(YY^T-hJ)g there. For each fixed planar unit direction v of g, write
    N= (J(Y.v)+Y (Jv)^T-(Jv)Y^T-h[(partial_(p_j)J)v]_j) J^-1,
    tr N=3 Y.v-h I.v.
The curvature contribution linear in a unit Hessian vv^T is
    - (Y.v)²-2h v^T Jv+h(Y.v)(I.v);
the gradient-square contribution is
    2(Y.v) tr N-2h v.partial_p tr N-tr(N²).
For these expressions use the Hamiltonian formula in ALGEBRAIC-DUAL-SEARCH.md: the gradient terms in div_x G at fixed velocity cancel by homogeneity of G in p, and at fixed p the trace of N scales as exp(-2sigma). The two unit choices v=e,e_perp give (3) on normalizing k(q)=1 at the evaluation point and P0=1; rescaling back multiplies the normalized Ricci ratio by k². The cross terms vanish by the reflection in the momentum meridian. The four coefficient identities were computed exactly for arbitrary fourth jets of k and are reproduced by [schur_two_base_conformal_audit.py](scripts/schur_two_base_conformal_audit.py).

At q=0 write zeta0=k_q(0), U0=U(0)>0. Since V=0 there,
    H1=-2, H2=-1, G1=0, G2=-alpha,
    alpha=1+zeta0²/(2 U0).
Comparing all planar orientations at q=0 forces
    S=alpha g tensor g+chi I.
Thus for u0=exp(-alpha sigma), Hess u0=-alpha u0 chi I, so locally
    u0=a|x_perp|²+b.x_perp+c
with constant a,b,c. On any nonempty open patch where g!=0 put r=chi/|g|². If r is constant there, the displayed quadratic form implies either
    r=0 (a=0), or r=-alpha/2 (a!=0 and |b|²-4ac=0).
Indeed r=-2a alpha u0/|grad u0|² and |grad u0|²=4a u0+|b|²-4ac.

At every q, equality for e parallel and perpendicular to g requires
    alpha(H1-H2)+G1-G2=0.                                 (4)
Moreover k²[r(H1+H2)+G2+alpha H2] must be constant in zeta at each fixed base point (this is the Ricci ratio for e perpendicular to g, divided by exp(-2sigma)|g|²). Differentiate both angular conditions at q=0, equivalently at zeta=zeta0. Using the two derivative identities above gives
    0=zeta0(-3 D0 zeta0+8U0+zeta0²)/(4 U0²),
    0=D0 U0 r+D0 U0-D0 zeta0²+5U0 zeta0 r+7U0 zeta0+2zeta0³.
If zeta0!=0, the first gives D0=(8U0+zeta0²)/(3zeta0). The second then determines one constant value of r (its r coefficient is nonzero). Substitution of the only two allowable values r=0,-alpha/2 gives respectively
    (2U0+zeta0²)(4U0+5zeta0²)/(3zeta0),
    (2U0+zeta0²)²/(3zeta0),
neither zero. Hence zeta0=0 and alpha=1. The second differentiated equation reduces to D0 U0(r+1)=0; if D0!=0 it forces r=-1, again neither of the allowable constant values 0,-1/2. Thus D0=0.

For alpha=1, multiplying (4) by 4Z² gives
    0=-D² V²-2D V³+2 E U V²-2U V²+4U V zeta+2U zeta²
          -3V⁴-2V³ zeta+3V² zeta²+2V zeta³.              (5)
On either side of zeta=0 put v=V/zeta, d=D/zeta. Smoothness gives v(0)=1 and (5) gives d(0)=-2. The system becomes
    U'=zeta d,
    zeta v'=1-v+zeta² v(d+1+v)/U,
    zeta d'=1-2/v-1/v²-d
              +zeta²(d²+2dv+3v²+2v-3-2/v)/(2U).
Primes now mean zeta derivatives. This singular ODE has a unique smooth germ with these initial data, by a simple integral argument rather than an appeal to a singular ODE existence theorem. Set delta v=v-1, delta d=d+2, and let M be the supremum of |delta v|+|delta d| on a small one-sided interval of length h. From the second equation integrate (zeta delta v)'=zeta² v(delta d+delta v)/U, giving sup|delta v|<=C h² M. From the last equation integrate (zeta delta d)'=(3-2/v-1/v²)+O(zeta²)(|delta d|+|delta v|) since the displayed polynomial vanishes at v=1,d=-2. The first term is bounded by C |delta v|, so sup|delta d|<=C' h² M. With h small this forces M=0. The same holds on the other side. Thus V=zeta, U=U0-zeta² near zero, and ordinary ODE uniqueness extends these identities throughout the finite-q interval on each side (U>0, V!=0 there). The defining identity q U=V(k-q zeta) now gives k k_q=U0 q, hence k²=k(0)²+U0 q². This is Riemannian. Ordinary Schur finishes the proof when sigma is nonconstant somewhere; when sigma is constant the metric is locally Minkowskian. QED.

This is a fixed-shape obstruction, not a general two-coordinate obstruction. In particular it does not contradict the positive linearized example in section 4, whose angular shape genuinely varies with x.

## 6. Status and recommendation

The most substantial progress is the explicit analytic non-Euclidean background and exact first-order solution. The two-coordinate problem differs qualitatively from the Euclidean and one-coordinate perturbation problems. The earlier finite-jet route only solved Ricci at one base slice (or its first derivative); the present linearized identity is global in angular variables and holds throughout the base domain. Nonetheless no exact nonlinear Ric=lambda L solution follows from it. The next worthwhile mathematical step is to identify the full range of the two-base linearized operator, including the residual compatibility along the translation direction, and construct a controlled right inverse on a constrained space before attempting analytic existence. Do not spend time on further finite base-jet fitting. The scalar-majorant proof remains the preferred established nonlinear counterexample.

Executed computations: exact rational field identities and ranks for the polynomial ansatz (degrees 10,11 inconsistent, degree 12 full column rank and compatible); six exact Cartesian checks; arbitrary-jet conformal formula and differentiated algebraic constraints. An initial direct symbolic scan exceeded the execution limit, and a modular preliminary scan was replaced with the exact coefficient solve. No independent review, formal verification or literature-priority claim. No new standard nonlinear ODE/PDE existence theorem is established. The frozen manuscript is unchanged.
