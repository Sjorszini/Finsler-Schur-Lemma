# Pre-submission audit of the frozen full-slit proof

12 December 2026. Mathematical reference: [frozen scalar-majorant manuscript](../manuscripts/ricci-schur-scalar-majorant.tex), commit 3de67158d306d3c4b4d2587a39a4d608f847ba3f. This is a new automated/assistant audit, not an independent human referee report. No error was found in the frozen main proof. The separate [publication draft](../manuscripts/ricci-schur-publication-draft.tex) adds context and explanatory details, leaving the frozen proof unchanged.

## 1. Geometry and curvature

In the author's full-spray convention the canonical equation is
    g_ij G^j = (y^k L_{x^k y^i}-L_{x^i})/2.
With N^i_j=G^i_{y^j}/2, linearizing xddot+G=0 gives the Jacobi endomorphism G_x-dot N-N² in the dynamical derivative D_t=dot+N. Its trace is div_x G-dot tr N-tr N². Here dot denotes y.partial_x-G.partial_y. Thus the sign and factors of two in the manuscript agree with the canonical Euler-Lagrange equations.

For any analytic H near (0,0), phi=1+wH defines a positive regular norm on a sufficiently small common base ball, even if H(0,0) is nonzero. Its full-slit differentiability follows from the real analytic maps r=|y|>0, z=x.y/r, s=z², w=|x|²-s. At x=0, g=Id for every y!=0; compactness of the Euclidean unit sphere gives uniform positivity. This reasoning does not depend on the sought Einstein equation.

The O(3) stabilizer of (x,y) forces G into the span of e and X at generic directions. Two-homogeneity and reversibility permit G=2r²(zae+BX) on w,s>0; the two coefficients are determined there by the speed and angular momentum conservation laws. Their rational formulas have denominators phi and K both equal to 1 at w=s=0, so they extend analytically as functions of w,s. In particular no regularity assumption at w=0 or s=0 is inferred from dividing by those variables. It follows instead from continuity of the regular norm and its canonical spray.

The conservation identities are checked directly:
    dot r=-2r²za, dot z=r(1-2wB),
    dot w=4rzBw, dot s=2rz(1-2wB).
Then dot acting on a reduced scalar is 2rz(partial_s+2BA).
The fiber derivative of F is phi e-2zhX with h=phi_w-phi_s.
Squaring the cross product gives w(phi+2sh)². Differentiating gives T M=-BM, with M=phi+2sh and T=partial_s+2BA. Since M+2AM=K, the two spray equations follow exactly.

The compact curvature formula was cross-checked against Mo-Zhou Prop. 5.2, arXiv:1202.4543v4, p.14. Their signed angle variable is z, their base radius is sqrt(w+s), and their half-spray coefficients are P_MZ=z(a-B), Q_MZ=B. Use d_r/r=2partial_w and d_z=explicit partial_z+2z(partial_s-partial_w). Symbolic subtraction of 2R1+wR3 from the manuscript expression gives identically zero for arbitrary functions a(w,s),B(w,s), after setting z²=s. This is an all-jet algebraic identity, not merely a low-order check.

A further coordinate check did not use any spherical formula to construct the spray: expand L in six local coordinate increments through degree four, compute its vertical Hessian, solve the full canonical Euler-Lagrange spray to degree two, and compute the coordinate Ricci trace at the expansion point. Compare with the conserved-momentum spray and compact Ricci expression. For the arbitrary test H=1/7+w/5-s/9+ws/11+w²/13+s²/17, exact equality holds at each of:
- x=(1/4,1/3,-1/5), y=(2,1,-1): Ric approximately -8.011187924740103;
- x=(1/3,0,0), y=(2,0,0): radial, Ric approximately -4.931972126841125;
- x=(0,1/3,0), y=(2,0,0): orthogonal, Ric approximately -13.261264839068048;
- x=0, y=(1,1,2): central, Ric=-72/7.

These are values for a test norm, not for the Einstein solution; the comparisons used exact rational arithmetic before printing decimals. The combined reproduction script is [schur_publication_coordinate_audit.py](scripts/schur_publication_coordinate_audit.py). During development one SymPy rational-domain conversion raised TypeError; replaced QQ(sympy_rational) by QQ.convert(sympy_rational), and all four checks then passed. This is a software conversion fix, not a mathematical correction.

## 2. First-order equations and stabilization

The integral inverses are verified by differentiating t*b(tw,s+(1-t)w) for J, t*b(w,ts) for I1, and t³*b(w,t²s) for I3. Thus (1+A)J=Id, (1+D)I1=Id, (3+2D)I3=Id. They also act as two-sided inverses on polynomials (or formal series), since these operators are triangular with nonzero diagonals. At fixed point a=PH+2wBh-wHa is precisely a phi=PH+2wBh. The V equation is the compact Ricci equation divided by two. The U equation is precisely the second spray equation, since at fixed point J(I3 V+a)=B.

No weight-decreasing operation occurs in an integral. For J this follows by binomial expansion: replacing an occurrence of s by w increases 2i+j. P raises weight by one; C=sE-wD is a sum of shifts of one and two. Every monomial contribution depending on an old unknown has positive total shift, except the terms involving the newly computed a+,V+, which themselves have this property. The source u phi² has positive weight. Differences of two iterates with equal weights below m therefore have equal weights below m+1 after updating, by factoring a difference from each product. This proves stabilization and formal uniqueness of the solution with zero constant coefficients. This step does not depend on convergence.

## 3. Convergence audit

The rescaled variables are w=epsilon v, epsilon=1/16, q=v+s, kappa=1/15. All comparison inequalities in the frozen proof were checked on coefficients, not pointwise on a real domain. J is a positive coefficient map and on Y(q) its P derivative is exactly kappa[Y(q)-Y(s+epsilon v)]. Thus J and PJ have the claimed majorants. I1 and I3 are positive diagonal multipliers, I3<=I1 on nonnegative coefficients. For C use its decomposition sE-epsilon vD. The exact identities
    sE I1Y=v[Y(v+s)-Y(v)],
    epsilon vD I1Y=epsilon v[Y(v+s)-I1Y]
give CI_k b dominated by (1+epsilon)qY, hence by 2qY. The differences on the right have nonnegative coefficients. No uncontrolled derivatives are required.

The three update bounds follow term by term. For a+: linear kappa Y and quadratic (4+1)qY². For V+: linear (2+4)kappa Y, source q(1+qY)²/2, quadratic (10+12+19+16)qY². For U+: linear (6+1+1)kappa Y/2, source q(1+qY)²/4, quadratic (57+5+22)qY²/2. All are dominated by Y/2+q(1+qY)²/2+60qY². The scalar equation is
    (120q+q³)Y²+(2q²-1)Y+q=0.
Its discriminant is 1-484q² and the displayed rationalized root is analytic near 0. Its Taylor coefficients are nonnegative by the recursive equation with constant coefficient zero. Induction therefore gives the stated uniform coefficient comparison for every polynomial iterate. Stabilization yields the same bound for the limit coefficients. On |v|+|s|<1/22 the majorant converges (one may shrink this open domain); termwise differentiation is valid on smaller neighborhoods by geometric decay. This gives the fixed point equations as analytic identities, including the integral outputs, rather than as finite Taylor identities. Compactness gives a common strong-convexity base ball; the majorant radius alone is not claimed to be a convexity radius.

The scalar weight-preserving Ricci contribution is -4(1+E)²(1+D)(3+2D)H. Its positive diagonal inverse has no zero divisor. Hence the scalar recursion uniquely matches the analytic fixed point in every weight. Direct evaluation at weights 1 and 2 gives H=-s/40-29w/960+...; with H=-s/40 the reduced curvature through weight two is s-9w/20, so the residual to correct is -29w/20 and the divisor is 48. The leading quartic-in-x coefficient of L is
    -29 |x|⁴ |y|²/480+17 |x|²(x.y)²/240-(x.y)^4/(96 |y|²).
It shows genuine nonquadratic velocity dependence. The main metric is reversible and does not lose any velocity directions.

## 4. Fresh computation log

A fresh local reconstruction of the archived scalar majorant script was executed with argument 12. It printed:
    All exact checks passed through total degree 12, after 24 iterations.
All coefficient comparison assertions, fixed point equations, reduced Ricci identity, known low-order coefficients and the scalar radical identity passed. The two new coordinate/Literature scripts were executed separately and then combined into the repository reproduction script. In particular the arbitrary-jet check printed:
    Mo-Zhou equation 2 R1+w R3 agrees identically for arbitrary a,B jets.
The coordinate check printed exact agreement at all four points listed above. These checks are finite computational corroboration (except the arbitrary-jet polynomial identity), not an independent proof of analytic convergence. The convergence audit is the mathematical argument in section 3.

## 5. Literature and scope

Inspected the actual pages of the following sources:
- Bao and Robles, Ricci and Flag Curvatures in Finsler Geometry, in A Sampler of Riemann-Finsler Geometry (2004), p.242 Lemma 11: regular Randers Einstein metrics in n>2 are Ricci-constant. https://library.slmath.org/books/Book50/files/06BR.pdf#page=46
- Mo and Zhou, The curvatures of spherically symmetric Finsler metrics in R^n, arXiv:1202.4543v4, p.14, Prop. 5.2 and Remark 5.3: their Einstein equation and the suggestion to investigate Schur's theorem in this class. https://arxiv.org/pdf/1202.4543#page=14
- Villaseñor, Schur theorem for the Ricci curvature of any weakly Landsberg Finsler metric, arXiv:2304.08933, p.14, Theorem 4.1 and Cor. 4.2: mean Landsberg/averaged identity, and constancy under the stated extra hypothesis. https://arxiv.org/pdf/2304.08933#page=14

Recent search found Jintang Li, Some results of Einstein Finsler manifolds, JMAA 554(2), 129993 (15 Feb 2026), DOI 10.1016/j.jmaa.2025.129993. Its abstract concerns Ricci-quadratic and compact Landsberg restrictions, not unrestricted regular metrics. Search also surfaced On spherically symmetric almost Ricci solitons (2026), publisher PII S0926224526000458; a search excerpt says Schur's theorem fails in general, but the full article was inaccessible in this session and the context/hypotheses of that sentence are unresolved. Do not infer either a prior full-slit counterexample or a confirmed priority claim from that excerpt. A seemingly 2026 Publicationes Mathematicae Debrecen result turned out to be the 2009 article Einstein Landsberg metrics (DOI 10.5486/PMD.2009.4152), not a new paper. The focused search did not establish a preceding unrestricted full-slit example, but exhaustive priority verification remains necessary.

The theorem directly answers the question discussed by Mo-Zhou under the convention Ric=(n-1)K F², where here n=3 and K=|x|²/2. It does not conflict with the weakly Landsberg theorem: a nonconstant coefficient forces the metric not to be weakly Landsberg on regions where its differential is nonzero. The flag-curvature Schur statement is distinct.

## 6. Publication draft and editorial decisions

A separate manuscript, ricci-schur-publication-draft.tex, adds an abstract, references, precise distinction between the two-homogeneous Ricci trace and Ric/F², the vertical Ricci tensor statement, and the leading nonquadratic term. The mathematical construction and majorant are unchanged. Author/affiliation details are left to the author; source is saved but the new draft was not compiled in this turn. The original frozen manuscript is retained.

One minor error in the archived long exposition ricci-schur-heefer.tex, line 298, was identified: h=1+t²h' does not have a factorially divergent formal solution; its unique formal solution is h=1. The intended illustrative example is h=t+t²h', with formal coefficients h_n=(n-1)! for n>=1. This is unrelated to the convergence estimates and does not affect the frozen manuscript. Preserve the archive and use the correction in future expanded versions.

Next: obtain an independent human referee-style audit, verify final bibliography and the inaccessible recent soliton article, then prepare the author-approved manuscript. No submission or external contact was made. No finite closed-form example was found and no further closed-form search was undertaken in this review turn.
