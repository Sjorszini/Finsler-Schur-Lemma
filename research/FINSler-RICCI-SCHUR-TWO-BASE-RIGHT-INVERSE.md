# Local degreewise right inverse at the exceptional Minkowski background

12 December 2026. Follow-up to [TWO-BASE-LINEARIZED](FINSler-RICCI-SCHUR-TWO-BASE-LINEARIZED.md), at the author's request for a bounded right inverse and a standard analytic existence argument. We obtain a complete finite-compatibility criterion and a bounded right inverse **at each homogeneous base degree** in the reversible simultaneous O(2)-invariant class, for analytic angular functions on the whole slit. We also identify a second-order obstruction for the previous exact linearized tangent and for a particular kernel-adjusted tangent. No uniform inverse on a single analytic Banach space, nonlinear constraint propagation, or exact new nonlinear counterexample is established.

## 1. Conventions and linearized operator

Heefer conventions: L=F², g_ij=barpartial_i barpartial_j L/2, xddot^i+G^i=0, N_i^j=barpartial_i G^j/2, Ric=R^i_ij y^j. Use x=(x¹,x²), with the translation x³ suppressed. The Minkowski background is

    L0=sqrt((y³)^4+2(y³)^2 |y_perp|²+|y_perp|^4/2).

It is positive and strongly convex on the full slit, as proved in TWO-BASE-LINEARIZED. Let K0=F0* denote its dual norm, f=K0|_(S²) its restriction to the auxiliary Euclidean momentum sphere, and nu=p/|p|. For a variation h of the dual norm restricted to the sphere, write P h for the linearization of -Ric/L, composed with the Legendre map. This composition causes no extra term at the Minkowski background, whose Ricci scalar vanishes identically.

Put
    a_A=K0_(p_A),    D=a_A partial_A,
    B_f=nabla²_S f+f I,
    E_f psi=tr(B_f^-1(nabla²_S psi+psi I)).
At each direction a_A is independent of x. The linear operator P has constant base coefficients (operators in the angular variables), and only second base derivatives occur. The previous [ANISOTROPIC-ACCELERATION](FINSler-RICCI-SCHUR-ANISOTROPIC-ACCELERATION.md) factorization for a pure base direction xi gives
    P_xi((a_A xi_A) psi)=-(a_A xi_A)^3 E_f psi/2.
This is a polynomial identity in xi, valid for every xi in the base plane. Replacing xi_A by commuting partial_A proves the local operator identity

    P(D psi)=-D³ E_f psi/2.                              (1)

Here D³ acts AFTER E_f; these two operators do not commute in general. No Legendre inverse need be differentiated in proving (1).

E_f is uniformly elliptic on the sphere and self-adjoint in the positive measure dmu=det B_f dOmega. Its kernel is precisely the three restrictions nu_i of linear functions. These facts, including the elementary mixed-determinant proof of the kernel assertion in dimension three, were established in ANISOTROPIC-ACCELERATION, section 3. Consequently the inverse on the dmu-orthogonal complement exists, satisfies the standard Schauder estimate C^{k,alpha}->C^{k+2,alpha}, and maps analytic data to analytic functions by analytic elliptic regularity.

## 2. Complete local degreewise solvability

For an even nonnegative integer n=2d, let S(x,nu) be homogeneous polynomial of degree n in the two base variables, with real analytic angular coefficients on S². Assume simultaneous O(2) invariance of x and nu_perp, and invariance under nu_3 -> -nu_3. The unknown h has base degree n+2 and the same symmetries. (These imply separate evenness in nu_perp.) These are the symmetries of the previous linearized solution and are retained under the nonlinear equation.

**Theorem.** P h=S has a globally angular-analytic solution of this type if and only if its finite axial Taylor system through angular order n+4 at the positive translation pole is compatible. The solution may be chosen by a linear right inverse for each n, bounded in the divided-source coefficient norm described below. No separate global angular boundary condition remains.

### Step A: the finite axial system and its analytic extension

At a translation pole, use local planar angular coordinates nu_perp. P preserves angular vanishing order: if h vanishes to order k at the poles then so does P h. One direct proof uses the primal chart y³=1, z=y_perp. The corresponding variation l of L has the same vanishing order because at fixed covector p,
    delta K(p)=-l(y)/(2K0(p)), y=partial_p(K0²/2),
and the background angular Legendre map is an analytic local diffeomorphism preserving the poles. In the linearized full canonical spray
    delta G^i=g0^ij (y^A partial_A barpartial_j l-partial_j l)/2,
the two planar components have order >=k, and the third has order >=k+1: g0^A3=O(|z|³), partial_3 l=0, vertical derivative barpartial_3 preserves angular order, and y^A has order one. In
    delta Ric=div_x delta G-y^A partial_A(div_y delta G)/2
the factor y^A compensates for any loss from a planar vertical derivative. Dividing by L0 does not change order. This proves the claimed filtration.

Thus the finite jet system through order n+4 is a well-defined finite-dimensional linear map; higher angular jets cannot affect it. If this system is compatible, choose a linear solution by finite-dimensional linear algebra. Extend that jet analytically to all directions, for example by a polynomial in nu_perp, separately homogeneous polynomial in x and with the stated symmetries. This matches both poles by reflection. Call the extension h_*. Subtract P h_* from S, obtaining a source S_rem vanishing at the poles through order n+4, hence to order n+6 by evenness.

### Step B: elementary triple primitive regular at the poles

For the fixed rotational background,
    a_A=rho(nu) nu_A, rho>0.
The factor rho is analytic on the entire sphere: rotational invariance makes the planar gradient radial, positive for nonzero planar covectors by strict convexity, and the quotient by the planar radius has a positive limit from the transverse Hessian at the poles. It is also positive at the equator. Write
    u=|x|², v=|nu_perp|², b=x.nu_perp, c=x¹nu_2-x²nu_1.
Every invariant analytic homogeneous source of base degree n has the unique form
    S_rem=sum_(j=0)^d u^(d-j) b^(2j) S_j(v),
with S_j analytic near [0,1]. For 0<v<1 this follows by resolving x along and perpendicular to nu_perp, using reflection and homogeneity; at the poles the analytic Taylor expansion consists of simultaneous O(2)-invariant polynomials in x,nu_perp, generated by u,b,v, and at the equator reflection in nu_3 gives analytic dependence on nu_3²=1-v. The monomials u^(d-j)b^(2j) are linearly independent for fixed nu_perp!=0 as polynomials in x. Angular vanishing to order n+6 therefore gives
    S_j(v)=v^(d-j+3) s_j(v)
with s_j analytic near the entire real interval.

At v>0 hold c fixed and integrate three times in b, since D=rho v partial_b. The triple primitive with zero first three initial data at b=0 is
    J=b³/(2 rho³ v³) integral_0^1 (1-s)²
           S_rem(x+(s-1)b nu_perp/v,nu) ds.
Substitute the factored coefficients: u is replaced by u+(s²-1)b²/v and b by s b. All negative powers of v cancel, giving the explicit regular formula

    J = b³/(2 rho³) sum_(j=0)^d b^(2j) s_j(v)
              integral_0^1 (1-s)² s^(2j)
                     [v u+(s²-1)b²]^(d-j) ds.             (2)

This is analytic on the entire sphere and homogeneous of degree n+3 in x. It has the same simultaneous O(2) and nu_3-reflection symmetry; it is odd in nu_perp. The identity D³ J=S_rem holds on v>0 by differentiation of the triple primitive and extends to the poles by continuity. No singular angular boundary-value problem appears here.

### Step C: remove the three elliptic moments without changing the source

To solve E_f psi=-2J we require integral J nu_i dmu=0. The i=3 moment is already zero by nu_3 reflection. The planar moment vector M(x)=integral J nu_perp dmu is O(2)-equivariant homogeneous polynomial of degree n+3, hence M(x)=alpha u^((n+2)/2) x. This follows by evaluating at x=e1 and using reflection about the first coordinate, homogeneity and rotation.

Set
    J0=b c^(n+2).
This has the required symmetries, D² J0=0 (Db=rho v and Dc=0), and its moment vector is I_n u^((n+2)/2) x, where
    I_n=integral nu_1² nu_2^(n+2) dmu>0.
Indeed evaluate at x=e1. Thus replace J by J-alpha J0/I_n. All three moments now vanish and D³ J is unchanged. Choose psi=-2 E_f^-1 J orthogonal to the kernel, using the elliptic inverse coefficientwise in the homogeneous base polynomial. The inverse respects the symmetries because the fixed background and dmu do. Then
    h=h_*+D psi
solves the entire linearized equation by (1). It is analytic in the angular directions by elliptic analytic regularity and a polynomial in the base. This proves sufficiency; necessity was the filtration argument in Step A.

### Step D: precise boundedness, and its limitation

Fix n, integer k>=0 and 0<alpha_H<1. Use any coefficient norm for the finitely many base monomials. Fix a linear right inverse of the finite axial matrix on its range and a polynomial jet extension. Equip compatible sources with the norm given by the size of their finite axial coefficient vector plus
    sum_j ||s_j||_(C^{k,alpha_H}[0,1]),
where s_j are the divided remainder functions after the fixed extension. These are concrete functions from Step B, not the unknown inverse. On the finite jet range and on the divided remainder functions the construction is linear. Formula (2), multiplication by fixed analytic rho^-3, and finite polynomial integration bound the C^{k,alpha_H}(S²) coefficient norm of J. The finite moment correction is bounded because I_n>0. The ordinary elliptic Schauder estimate bounds psi in C^{k+2,alpha_H}; taking D differentiates only a fixed-degree base polynomial and multiplies by fixed angular coefficients. Hence
    ||h||_(coefficient C^{k+2,alpha_H})
          <= C_(n,k,alpha_H) ||S||_(divided-source norm).
This is a bounded right inverse per homogeneous base degree in a specified constrained space. It is NOT a uniform inverse over n or an inverse with two-derivative gain in ordinary unweighted source norms. The high-vanishing primitive itself is explicit; for instance I_n >= (min det B_f) 4 pi/[(n+3)(n+5)], from elementary spherical integration. But the finite axial systems and their division losses still require estimates for an infinite analytic series. The theorem does not show that the nonlinear residual lies in the constrained space. One cannot apply an ordinary implicit function theorem yet.

## 3. Actual compatibility conditions at the next nonlinear order

Use the positive-sign primal normalized linear operator Q l=delta Ric/L0. In the chart y³=1 write z=y_perp, v=|z|², u=|x|², b=x.z. A base degree 2m variation has angular Taylor basis
    u^(m-j) b^(2j) v^(k-j), 0<=j<=min(m,k)
at angular degree 2k; its output has corresponding degree 2m-2. The operator preserves angular filtration. Its same-order block is the Euclidean planar operator
    D0 partial_x.partial_z /2 -Delta_x/2 -D0² Delta_z/4,
    D0=z.partial_x,
because g0^AB=delta_AB+O(v), g0^A3=O(|z|³). The lower angular jets affect later orders. The diagonal block has a useful factorization on directional potentials: P_plane(D0 psi)=-D0³ Delta_z psi/4, using [partial_x.partial_z,D0]=Delta_x and [Delta_z,D0]=2 partial_x.partial_z. Exact rank scans of the diagonal blocks for m=1,...,10 and k=0,...,20 found one missing rank at 1<=k<m and no missing rank otherwise; this is a finite checked pattern, not asserted as an all-order theorem.

The full finite normalized curvature matrices were evaluated for m=2,3,4,5 and the needed lower truncations, with the displayed invariant formula of TWO-BASE-LINEARIZED. The tested matrices have additional cokernel dimension at each of k=1,...,m-1. In particular for the nonlinear correction to the base-quartic tangent, m=4, n=6 and k=0,...,5 (angular order 10), the matrix has 18 rows, 20 columns, rank 15. By the theorem above these three compatibility conditions completely characterize the angular range at this base degree within our symmetry class. The conditions are not merely necessary finite-jet tests. For clarity write source coefficients in order of k and then j, with source basis u^(3-j)b^(2j)v^(k-j). A basis of left null vectors, omitting trailing zeros, is:
    (0,0,1);
    (0,8/5,0,8/5,-4/5,1);
    (-1/3,44/225,0,-256/225,64/675,0,-16/15,8/27,-14/45,1).
A constant angular source lambda2*u³ has first two compatibility values zero and third value -lambda2/3. Thus lambda2 can address only the third condition.

### The original tangent does not extend to order epsilon²

Let l be the explicit rational angular polynomial tangent from TWO-BASE-LINEARIZED satisfying delta Ric=u L0. Suppose
    L_epsilon=L0+epsilon l+epsilon² l2+...,
    lambda_epsilon=epsilon u+epsilon² lambda2+....
At the translation pole the trace-free part of the quadratic angular coefficient of Q l2 is zero, for EVERY translation-invariant correction l2 (not merely rotationally invariant), by the exceptional eta=-1/4 identity. Since L0 is isotropic to quadratic order, the trace-free part of Ric^(2)-u l must vanish. Here Ric^(2) is the coefficient of epsilon² computed on L0+epsilon l without l2, not the second derivative (which would have a factor two).

At x=(1,0), y³=1 the exact difference between the z1² and z2² coefficients of Ric^(2)-u l is
    10512211/291157520 !=0.
The calculation used the canonical equation g G=(y^A partial_A barpartial L-partial L)/2, solving the spray in epsilon:
    g0 G1=S(l),   g0 G2=-(barpartial² l/2) G1.
Inserting these into Ric=div_x G-y^A partial_A tr N+G^i barpartial_i tr N-tr(N²) gives Ric^(2) directly. Vertical derivatives in the y³=1 chart use barpartial_3 on a degree-r function as r-z.partial_z. The check of Ric^(1)=u L0 also passes exactly. Therefore this particular first variation has no second-order nonlinear extension in the translation-invariant class, even allowing the correction to break its rotational symmetry.

### A kernel adjustment cancels the first obstruction, but not all of them

There is a second exact full-slit linearized solution l_alt of the same invariant form, with A,B,C rational functions of t=(y³)²/|y|², having denominator a constant times t²-2t-1. This denominator has no zero on [0,1]. Both l and l_alt satisfy Q l=Q l_alt=u identically in the rational function field in t (fresh exact check), so their difference is a genuine linearized kernel direction. The alternative coefficients are in the reproduction script, not a numerical fit.

For the family l_k=l+k(l_alt-l), write its axial expansion in the form
    u²(a0+a1 v+a2 v²+...)
     +u b²(b0+b1 v+...)+b^4(c0+...).
Direct symbolic calculation for arbitrary such axial coefficients gives the trace-free difference at x=e1:
    TF=2(14a0²-28a0 a1-56a0 a2-18a0 b0-40a0 b1
                             -18a0 c0-4a1 b0+b0²).
The linearized equation gives a0=-1/8 and 4a0-8a1+2b0=0. Substituting the two exact solutions yields
    TF(k)=(17815020014006 k+27545556459529)/762931404799280.
Thus k*=-27545556459529/17815020014006 cancels the first obstruction exactly, at all base points by homogeneity and symmetry. The adjusted tangent still has Q l_k*=u identically.

However the complete finite matrix test on the source
    (u l_k* - Ric^(2)(l_k*))/L0
gives the three compatibility values
    0,
    2027657292999169/356300400280120,
    -14208323263623043631/224469252176475600.
The second is nonzero and cannot be changed by adding a constant angular lambda2. Equivalently ranks of the matrix, the matrix augmented by the lambda2 column, and the latter augmented by this source are 15,16,17. All these are exact rational computations. Therefore this particular adjusted tangent also cannot extend to second order. In fact if a smooth translation-invariant correction and arbitrary lambda2 existed on a ball about the base origin, averaging over the background symmetries and taking the homogeneous base degrees 8 and 6 respectively would yield a solution of this finite matrix equation, since Q is constant-coefficient of base order two and the quadratic source is homogeneous of base degree six. Thus breaking the rotational symmetry of the correction does not evade this obstruction for the fixed tangent. Other choices of tangent or backgrounds are not ruled out.

This computation is not an attempt to prove existence by matching ever more nonlinear jets. It tests a finite set of necessary and sufficient range conditions obtained from the degreewise inverse. It proves that even exact global linearized solvability does not ensure the required nonlinear compatibility.

## 4. Status

The local degreewise right inverse is a mathematical construction using (1), the ordinary triple integral (2), one explicit moment correction and compact elliptic theory. The actual matrix and quadratic residual tests were executed using exact arithmetic. During development one symbolic assertion needed simplification before equality testing, and one field generator was shadowed by a local polynomial variable; both software issues were corrected and the computations rerun. A longer scan of full axial block matrices timed out after the smaller degrees; no exhaustive rank pattern or uniform estimates are claimed. The exact numerical values for the tested finite matrices and tangent obstructions are in the reproduction scripts.

This is a genuine improvement in understanding the linear range. It is still not an analytic nonlinear implicit-function theorem: the constants in the inverse may grow with the base degree, and the nonlinear compatibility equations must themselves be solved with the available kernel freedom. The two particular first-order solutions do not extend. A proof for general compatible nonlinear data would require estimates and a constraint-solving mechanism not provided here. No independent review or literature-priority claim. The earlier scalar-majorant exact counterexample remains unchanged.

Reproduction scripts: [finite axial range matrices](scripts/schur_two_base_axial_blocks.py) and [nonlinear compatibility and kernel adjustment](scripts/schur_two_base_nonlinear_compatibility.py). The equivalent local calculations were executed successfully; the consolidated repository scripts have not yet been rerun from a fresh checkout. For the latter, run from the scripts directory with the earlier two-base linearized and coordinate-audit modules present.
