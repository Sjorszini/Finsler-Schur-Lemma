# All-order polynomial recursion for the rational Jacobi choice

12 December 2026. Follow-up to [axial choice and projective rigidity](FINSler-RICCI-SCHUR-AXIAL-CHOICE-PROJECTIVE.md). We prove the conjectured all-order rationality of the angular coefficients, prove their exact degree and two leading coefficients, and obtain an analytic strongly convex extension on a common conic region over all of R³. The polynomial recursion avoids all rational integration and logarithmic residue computations. The convergence/extension argument still uses the established local analytic existence theorem once; it is not an independent replacement for the elementary local majorant proof.

## 1. Statement

Use the normalized reversible spherical metric L=|y|² f(w,s) on R³, where s=(x.y)²/|y|² and w=|x|²-s. The radial transverse Jacobi length is K(r)=r/(1+r²). Thus M(s)=1+s b1(s)=(1+s)^(-2) and

    Lambda(u)=4(3-u)/(1+u)^2,      u=|x|².

The unique normalized analytic solution near (w,s)=(0,0) from the earlier existence theorem has the following structure. Set

    v=1+s,   xi=w/v^4,
    f=1+v² H(xi,v),   H=sum_(j>=1) P_j(v) xi^j.

Here P_j is a polynomial over Q (its argument is now v rather than s). For every j>=1,

    P_j'(0)=P_j(0),
    deg P_j=3j-2.

For j>=2 its two leading terms are

    P_j(v)=(-1)^j [v^(3j-2)+j v^(3j-3)] + terms of degree <=3j-4.

For j=1, P_1=-v-1 exactly. The polynomials can be computed without rational functions in v, using only polynomial arithmetic, differentiation, coefficient extraction and division by positive integers (the coefficient formula below also has a minus sign).

The series has an analytic continuation and positive definite fundamental tensor on the reversible conic region

    A_delta={ (x,y) in TR³ slit : w/(1+s)<delta },

for some common delta>0. It is Einstein with the displayed Lambda on this region. A_delta contains every radial direction at every base point and the entire slit over a sufficiently small ball. It contains a fixed double cone of angular directions about the radial line at every nonzero x, but we do NOT claim convexity of this entire double cone as a set, a full slit over all R³, maximal continuation, or completeness.

## 2. Polynomial form of the curvature

All series computations in sections 2-4 are formal in xi; coefficients are polynomials in v. Use the dimension-three half-spray notation a,B,J of the earlier spherical calculation, so G_half=|y|²(z a e+B X), with e=y/|y|, z=x.e, X=x-ze. The Ricci trace R=Ric/|y|² is independent of whether the half-spray or thesis full-spray convention is used consistently.

Set E=xi partial_xi, D=v partial_v-4E (the latter represents v partial_s at fixed w), and abbreviate

    f=1+v² H,        A=(D+2)H,
    ellbar=v³ A-H_xi,
    Tbar=v² f+(v^4 xi-s)ellbar+2 xi s [v³(D-2)ellbar-ellbar_xi],
    Deltabar=f Tbar-v² xi s ellbar²,

    Bbar=[f(v^4 A/2-v H_xi+s(D-2)ellbar)
                    -s v² ellbar A/2]/Deltabar,
    abar=(A/2-xi ellbar Bbar)/f,
    Jbar=4v² abar-2(1+E)Bbar+2v³ xi(D-1)Bbar.

These are precisely f_s=v A, ell=f_s-f_w=v^(-2)ellbar, T=v^(-2)Tbar, Delta=v^(-2)Deltabar, B=v^(-1)Bbar, a=v abar, J=v^(-1)Jbar. Substitute the rescaling into the established spherical spray and trace formulas to get Rbar=v² R:

    Rbar=2v³ abar+4s v²(D+1)abar+4v(1+E)Bbar-v Jbar-2s(D-1)Jbar
         +2s v² abar Jbar+2v^4 xi Bbar Jbar
         +4s v³ xi Bbar(D-1)Jbar-4s Bbar E Jbar
         -4s v^4 abar²-4v^6 xi Bbar abar-8s v^5 xi Bbar(D+1)abar
         +8s v² Bbar E abar+4v^4 xi Bbar²
         -s[v² abar-(1+2E)Bbar+2v³ xi(D-1)Bbar]^2
         -s[v² abar-Bbar]^2.

The source is

    Lambar=v² Lambda(w+s)=(16-4v-4v^4 xi)/(1+v³ xi)^2.

Write C=Lambar f-Rbar. Notice that f, Deltabar and 1+v³ xi all have constant xi coefficient 1 (for Deltabar use P1=-v-1). Thus all divisions in xi series have polynomial coefficients: at each order subtract already known products, with no division by a nonconstant polynomial in v. All curvature coefficients are well-defined polynomials, even at v=0, an auxiliary complex location outside the physical region.

## 3. Cancellation at v=0 and the polynomial recursion

Suppose H has polynomial coefficients satisfying H_v(xi,0)=H(xi,0). This includes any truncation with the property. Put h0=H(xi,0). Then H=(1+v)h0+O(v²), ellbar_v(xi,0)=ellbar(xi,0), and

    Bbar=2+v² b+v³ c+O(v^4),
    abar=h0+(3/2)v h0+O(v²).

Here b,c are formal series in xi. To check the first assertion, set ellbar=ell. The denominator of Bbar modulo v² is -s(1+2E)ell; its numerator modulo v² is -2s(1+2E)ell+v(s ell_v+ell). The final bracket vanishes at v=0. The constant-in-v denominator is invertible as a series in xi because its xi constant term is 1. For the second assertion use A=(2-4E)h0+v(3-4E)h0+O(v²), ell(xi,0)=-partial_xi h0 and ell_v=ell at v=0.

Consequently

    Jbar=-4+v² J2+v³ J3+O(v^4),
    J2=-2(1+E)b+4h0,
    J3=-2(1+E)c+6h0-4xi.

Inserting these expansions in the trace gives

    Rbar=16-4v+v²[4h0+4(1+E)b]
                 +v³[6h0+2(1+E)b-32xi]+O(v^4).

For a direct bookkeeping check, the terms with an explicit factor s=v-1 contribute -16s+s v²[-4h0-4(1+E)b]+s v³[-12h0+32xi]; the remaining terms contribute 12v+v³[-2h0+6(1+E)b], up to order v³. On the other hand

    Lambar f=16-4v+16v² h0+v³[12h0-32xi]+O(v^4).

Thus the exact residue identity, coefficientwise in xi, is

    C=v² A0+(v³/2) A0+O(v^4),    A0=12h0-4(1+E)b.       (*)

This is the mechanism behind all the previous rational primitives.

For j>=2 take H_<j=sum_(i<j) P_i xi^i and calculate the known polynomial C_j=[xi^(j-1)] C(H_<j). By (*) write uniquely

    C_j=v² A_j+(v³/2) A_j+v^4 Q_j(v),

where A_j is a rational number and Q_j is polynomial. The two quadratures from FULL-SLIT-QUADRATURES.md have F_j=[w^(j-1)](Lambda f_<j-R(f_<j)), d_j=2j, and

    F_j/M^(2j-3)=C_j/v^4,
    beta_j=M^(2j-3) r^(-3) integral_0^r t² F_j(t²)/(2j M(t²)^(2j-3)) dt,
    b_j=-M^(2j-1)/(j s) integral_0^s beta_j(u)/M(u)^(2j-2) du.

In the first integral v=1+t², and the singular-looking part has an explicit primitive:

    t² [A_j/v² + A_j/(2v)] = d/dt [A_j t³/(2(1+t²))].

For a polynomial Q(v) define I_3 and I_1 by expanding in s=v-1 and applying the elementary diagonal rules

    I_3(s^k)=s^k/(2k+3),     I_1(s^k)=s^k/(k+1).

The regular part integrates as integral_0^r t² Q(1+t²) dt = r³ I_3(Q)(1+r²). Substitution into the second integral proves the completely polynomial recurrence

    P_j= -(1/(2j²)) I_1[ A_j v/2 + v² I_3(Q_j) ].           (**)

Indeed b_j=M^(2j-1) P_j. Since (s P_j)' equals -(A_j v/2+v² I_3(Q_j))/(2j²), it vanishes at v=0, s=-1. This is precisely P_j'(0)=P_j(0). Starting with P1=-1-v, induction proves all-order polynomiality and the relation at v=0. The integration constants are the same regular-at-s=0 ones as in the earlier quadrature construction; the coefficientwise uniqueness there proves equality with the Taylor coefficients of the locally convergent solution. This is an all-order proof, not an extrapolation from finitely many computed coefficients.

## 4. Exact degrees and highest coefficients

A second rescaling explains the degree pattern. Set tau=w/v=v³ xi and epsilon=1/v. For a series f(tau,epsilon), define

    D0=-tau partial_tau-epsilon partial_epsilon,
    ell0=D0 f-f_tau,
    T=f+(tau-1+epsilon)ell0+2tau(1-epsilon)(D0 ell0-ell0-ell0_tau),
    Delta=f T-tau(1-epsilon)ell0²,
    N=f(D0 f/2-f_tau+(1-epsilon)(D0 ell0-ell0))
             -(1-epsilon)ell0 D0 f/2.

Here f_s=epsilon D0 f, f_w=epsilon f_tau, ell=epsilon ell0 and the original spray numerator is epsilon N, so B=epsilon N/Delta.

Take the reference profile

    f_ref=1/[1+(1+epsilon)tau]
         =1+v² sum_(j>=1) P_j^ref(v) xi^j,
    P_j^ref=(-1)^j (v+1)^j v^(2j-2).

It is not claimed Einstein. By direct differentiation with the displayed operators,

    Delta_ref=epsilon² (tau+1)(-2epsilon tau+6tau²+7tau+1)/
                  (1+tau+epsilon tau)^4,
    N_ref=epsilon² (-2epsilon tau+6tau²+13tau+4)/
                  [2(1+tau+epsilon tau)^4],
    (f-s ell)_ref=epsilon² (2tau+1)/(1+tau+epsilon tau)^2.

In particular for ANY formal series f=f_ref+O(epsilon²) coefficientwise in tau, with the fixed constant and first angular coefficient, Delta and N are divisible by epsilon². The same is true of f-s ell=f-(1-epsilon)ell0. All the differential operators defining them preserve the epsilon² ideal. Delta/epsilon² has constant tau coefficient 1 (because the axial data give Delta=M=epsilon²). Consequently B=O(epsilon) and a=epsilon[(D0 f)/2-tau ell0 (N/Delta)]/f=O(epsilon), coefficientwise. The original J is also O(epsilon). In the trace, partial_s=epsilon D0, partial_w=epsilon partial_tau, s=(1-epsilon)/epsilon and w=tau/epsilon. Every term in R is then O(epsilon). The source Lambda(w+s)f is O(epsilon) too, since Lambda=4[4epsilon²-(1+tau)epsilon]/(1+tau)^2.

Inductively assume deg(P_i-P_i^ref)<=3i-4 for 2<=i<j (and P1=P1^ref). Complete the profile at all orders i>=j using the reference polynomials, obtaining f_trial. In tau,epsilon coordinates f_trial=f_ref+O(epsilon²), because the coefficient of tau^i is epsilon^(3i-2)P_i(1/epsilon). Also every polynomial in this trial satisfies the relation at v=0: for i>=2 the reference polynomial is divisible by v². Thus the proof of (*) applies without change. Its residual C_j at xi order j-1 is polynomial. From the O(epsilon) curvature estimate just proved and xi=tau/v³ we have

    C_j(v)=v^(3j-3) [tau^(j-1)] v²(Lambda f_trial-R(f_trial))
          = O(v^(3j-2)) as v -> infinity.

Therefore deg C_j<=3j-2. The residual at this order only uses the angular coefficients up to and including order j: this follows either from the earlier leading w variation formula or directly from the rescaled spray formulas (only one unbalanced xi derivative, since ellbar_xi occurs multiplied by xi). The exact variation at order j is linear. Applying (**) to the trial residual computes the correction P_j-P_j^ref, rather than P_j itself. The recurrence reduces the polynomial degree by at least two when deg C_j>=4; in lower degree the output has degree at most one. For j>=2 this gives deg(P_j-P_j^ref)<=3j-4. The induction begins with P1=P1^ref. This proves the claimed exact degrees and top two coefficients, independent of convergence.

## 5. Convergence on a common larger conic region

This section assumes the previous local analytic existence/majorant theorem for analytic radial sources, not a new independent convergence proof. That theorem gives H analytic near xi=0,v=1. There are constants C0,A>0 and 0<r0<1 such that on |v-1|<=r0 the polynomial coefficients satisfy |P_j(v)|<=C0 A^j (for example by the usual Cauchy estimate in xi on a smaller polydisc). Write P_j(v)=sum_(k=0)^(3j-2) a_jk (v-1)^k. The elementary one-variable Cauchy estimate gives |a_jk|<=C0 A^j r0^(-k).

Consequently for any finite R0 the series in xi converges uniformly for |v-1|<=R0 and sufficiently small |xi|: use |P_j(v)|<=C0 A^j (3j) max(1,R0/r0)^(3j-2). In particular H extends analytically across the auxiliary location v=0 in the rescaled coordinates (this is not a physical singularity of the base).

More importantly, put q_j(epsilon)=epsilon^(3j-2) P_j(1/epsilon). These are polynomials by the degree theorem. For |epsilon|<=2,

    q_j(epsilon)=sum_k a_jk epsilon^(3j-2-k)(1-epsilon)^k,
    |q_j(epsilon)|<=C0 A^j (3j) max(2,3/r0)^(3j-2).

Thus f=1+sum q_j(epsilon) tau^j converges uniformly and absolutely for a fixed sufficiently small |tau|, all |epsilon|<=2. It is jointly analytic in the interior, by termwise differentiability on smaller polydiscs (or the elementary power-series criterion). The degree theorem yields f=f_ref+epsilon² times a jointly analytic function near tau=0, epsilon in [0,1]. Therefore Delta/epsilon², N/epsilon² and (f-s ell)/epsilon² are analytic there by the same divisibility calculation as in section 4.

For every epsilon in [0,1] at tau=0 we have

    f=1,   Delta/epsilon²=1,    (f-s ell)/epsilon²=1.

Compactness and continuity give a single delta>0 such that all three are positive for 0<=tau<delta and epsilon in [0,1]. In the actual geometry epsilon=1/(1+s)>0; the fundamental tensor plane block has first entry f and determinant Delta, and its remaining eigenvalue is f-s ell. All are positive. At w=0 the same result holds by continuity or the axial tensor diag(1,M,M). Hence the metric is strongly convex for all admissible velocities on A_delta. Positivity, two-homogeneity, reversibility and real analyticity follow directly.

The Ricci identity is exact: near each epsilon>0 the denominators are nonzero and the curvature identity holds coefficientwise in tau, since each coefficient was solved identically as a rational function in v. Analytic convergence and termwise differentiation give equality of the functions. The metric agrees with the original local full-slit solution by coefficient uniqueness. All x have radial admissible directions, and |x|²<delta suffices to include the full slit. For x!=0 the inequality tau=|x|² sin²(theta)/(1+|x|² cos²(theta))<=tan²(theta) gives the claimed common angular aperture. We do not infer global full-slit regularity, completeness, or a full-slit counterexample with no appeal to the old local convergence proof.

## 6. Exact checks and status

New polynomial implementation in [scripts/schur_polynomial_axial_recursion.py](scripts/schur_polynomial_axial_recursion.py) uses a truncated xi ring over Q[v]. It ran through j=12 and verified the polynomial residue identity at every step, exact degree 3j-2, both top coefficients, P_j'(0)=P_j(0), and vanishing of the original rescaled Ricci residual through xi degree 11 after inserting all twelve polynomials. It also reproduces b2,b3 from the prior rational integration. A separate arbitrary trial profile with several independent higher v coefficients satisfying the relation at zero verified (*) through xi degree five. The displayed three rational reference identities were computed independently by exact symbolic differentiation. These tests are checks, not the proof of all-order assertions.

The convergence proof on the common cone is elementary given the existing local convergence. No new standalone local convergence proof, finite closed-form full-slit metric, formal proof assistant check, or independent human review. Next useful question: obtain a direct estimate for (**) or sum the rescaled analytic profile near epsilon=0; unlike an unconstrained rational-ansatz search, this now has a proven polynomial structure at every order.
