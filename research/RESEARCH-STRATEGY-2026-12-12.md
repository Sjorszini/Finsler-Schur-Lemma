# Full-slit Ricci–Schur project: results and publication strategy

Decision recorded 12 December 2026 after the sequence of simplifications and a final focused closed-form search. Simplicity and rigorous full-slit regularity take precedence over extension, completeness, explicit radii, and other secondary properties.

## Freeze the main construction

**Preferred manuscript:** [ricci-schur-scalar-majorant.tex](../manuscripts/ricci-schur-scalar-majorant.tex), frozen source at commit 3de67158d306d3c4b4d2587a39a4d608f847ba3f (blob d5c883c4cd2069fd500b30463a98665439e91d52). Keep this version unchanged as a reference. Use a new draft for publication edits rather than replacing the mathematics simply to reduce page count.

The theorem constructs a reversible, positive-definite, analytic Finsler metric on the entire slit tangent bundle over a small ball in R³, with

    Ric = |x|² L,    L=F².

In the notation of Heefer's thesis, the full spray satisfies xddot^i+G^i=0, N_i^j=(1/2) barpartial_i G^j and g_ij=(1/2) barpartial_i barpartial_j L. Consequently the vertical Ricci tensor R_ij=(1/2) barpartial_i barpartial_j Ric satisfies R_ij=|x|² g_ij.

Set s=(x.y)²/|y|², w=|x|²-s, F=|y|(1+wH). The scalar recursion defines H by successively correcting weight m (w^i s^j has weight 2i+j) with the reduced Einstein residual divided by 4(i+1)²(j+1)(2j+3). The first terms of F/|y| are 1-ws/40-29w²/960. This is an exact infinite construction, not an Einstein polynomial truncation.

The preferred convergence proof uses three elementary integral operators and a positive scalar power series in q=16w+s:

    Y(q)=2q/(1-2q²+sqrt(1-484q²)).

The auxiliary iterates are dominated coefficientwise by Y. Stabilization plus this convergence bound proves the analytic identity on a common base ball. It needs no Banach implicit function theorem, no binomial-weighted norm, and no theorem about analytic singular differential equations.

## Keep the alternatives

These are the same normalized local metric for lambda=|x|², not different counterexamples.

| Version | Reason to retain |
|---|---|
| [Scalar-majorant manuscript](../manuscripts/ricci-schur-scalar-majorant.tex) | Preferred definition and elementary convergence |
| [First-order integral manuscript](../manuscripts/ricci-schur-first-order.tex) | Short alternative with two elementary norm inequalities |
| [Polynomial iteration](../manuscripts/ricci-schur-polynomial.tex) | One polynomial update and conserved-momentum derivation |
| [Expanded thesis-notation proof](../manuscripts/ricci-schur-heefer.tex) | Detailed exposition for reviewing the geometry and coefficients |
| [Earlier elementary proof](../manuscripts/ricci-schur-elementary.tex) | Alternative proof directly in L=F² |
| [General analytic existence theorem](FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md) | Arbitrary analytic radial source and general dimensions |
| [Geometric Jacobi cross-check](FINSler-RICCI-SCHUR-JACOBI.md) | Independent route to the curvature formula |

The separate rational axial choice K(r)=r/(1+r²) gives a different source lambda=4(3-|x|²)/(1+|x|²)², with polynomial rescaled angular coefficients proved at every order. See [all-order polynomial recursion](FINSler-RICCI-SCHUR-POLYNOMIAL-AXIAL-RECURSION.md). It is valuable mathematics but not simpler than the preferred construction; do not make its extension result the focus of the paper.

## Final focused closed-form investigation

Tried a nonspherical projective mechanism: adding a closed one-form beta to a reversible full-slit metric F0. The exact opposite-direction Ricci identities yield [closed-one-form rigidity](FINSler-RICCI-SCHUR-CLOSED-ONE-FORM-RIGIDITY.md).

- If both F0 and F=F0+beta are Einstein with coefficients K and lambda, then on beta!=0, K=4lambda, dK=d lambda=0, and lambda<=0. This needs neither spherical symmetry nor analyticity nor completeness.
- If F0 is any reversible Berwald metric, even if not Einstein, and F0+beta is Einstein, lambda is constant. Where beta and lambda are nonzero, the odd Ricci identity forces F0² to be quadratic in velocity, reducing to the regular Randers Schur theorem.

This rules out a natural simple construction from known backgrounds. It is not a classification of all projective deformations. Exact parity identities and differentiation were checked with SymPy; the proof and its hypotheses are recorded. No finite closed-form full-slit counterexample was obtained. No claim is made that one cannot exist.

Other recent avenues already investigated: [centered spherical projective rigidity](FINSler-RICCI-SCHUR-AXIAL-CHOICE-PROJECTIVE.md), [fixed-shape angular ODE](FINSler-RICCI-SCHUR-COMPACT-ANGULAR-ODE.md), [variable planar profile compatibility](FINSler-RICCI-SCHUR-PLANAR-INTEGRAL-EVOLUTION.md), [two-radical and fixed-shape obstructions](FINSler-RICCI-SCHUR-TWO-RADICALS.md), [rational/log-rational spherical obstruction](FINSler-RICCI-SCHUR-NONREVERSIBLE-RATIONAL-OBSTRUCTION.md), and [rational co-sphere graphs](FINSler-RICCI-SCHUR-DUAL-RATIONAL.md). Restricted failures must not be interpreted as a general nonexistence theorem.

## Next phase: review and paper preparation

1. **Independent mathematical review first.** Ask a Finsler geometer to audit the full-spray convention and curvature contraction, the rotational momentum derivation, the integral fixed point equations, the coefficient comparison and the uniform full-slit convexity argument. Ask an analyst to verify coefficient stabilization, bounds, and the passage to analytic identities. The frozen manuscript is short enough for line-by-line review.
2. **Reproduce computations.** The [scalar majorant audit](scripts/schur_scalar_majorant_audit.py), [first-order audit](scripts/schur_first_order_iteration.py), and [polynomial iteration audit](scripts/schur_polynomial_iteration.py) are complementary, not substitutes for the proofs. Run in a fresh environment and retain exact logs. In particular check the factor-of-two conventions and distinguish the Ricci scalar from normalized Ric/F². The final projective check is separately archived. Review all historical scripts only if their results are actually used.
3. **Prepare the paper.** Lead with the precise local dimension-three theorem and its single scalar recursion. Explain the geometry of w,s, the two conservation laws and the role of the auxiliary integral system. Include the elementary majorant. Give references to the known Randers/weakly Landsberg/flag-curvature Schur statements and distinguish them from the unrestricted Ricci question. Keep the analytic metric separate from the conic Randers manuscript. Do not claim a finite explicit expression, general global existence, completeness, or a literature-priority result.
4. **Do not pursue further routine simplification or finite-ansatz scans for now.** Reopen construction work only if review reveals a genuine issue or a genuinely different geometric mechanism promises an exact full-slit solution. A convergent series already specifies a legitimate metric.

Review status: no independent human review, formal proof-assistant verification, or exhaustive literature priority audit has yet been obtained. The LaTeX sources are in GitHub; binary PDFs from chat are not presumed archived. The previous simplified manuscripts are retained intact. This strategy supersedes the older handoff recommendations to keep searching for algebraic forms indefinitely.
