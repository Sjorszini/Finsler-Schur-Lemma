# Finsler Ricci–Schur research

## Current priority — full-slit paper and review (12 December 2026)

**Preferred mathematical proof:** [frozen scalar-majorant manuscript](manuscripts/ricci-schur-scalar-majorant.tex) (commit `3de67158d306d3c4b4d2587a39a4d608f847ba3f`). A local reversible real analytic Finsler norm regular on the whole slit in dimension three satisfies Ric = |x|² F². A single scalar recursion specifies the metric; three elementary integrals and a scalar majorant prove convergence. No finite closed form is claimed.

**[Publication draft](manuscripts/ricci-schur-publication-draft.tex)** — separate author-review source with introduction, normalization, references and the leading nonquadratic term. **[Pre-submission audit](research/FINSler-RICCI-SCHUR-PUBLICATION-AUDIT.md)** records the line-by-line checks, exact direct-coordinate tests including the axes and center, arbitrary-jet agreement with Mo–Zhou, and literature limitations. No independent human review or exhaustive priority check yet.

**[Research strategy](research/RESEARCH-STRATEGY-2026-12-12.md)**: freeze the mathematical proof, pause further speculative simplification, and prioritize independent verification and paper preparation. The final closed-form search gave a [closed-one-form projective obstruction](research/FINSler-RICCI-SCHUR-CLOSED-ONE-FORM-RIGIDITY.md), not a new elementary counterexample.

The older sections below are historical records, superseded for the current full-slit project by this section. The conic Randers manuscript is a separate project.


Research on the Ricci–Schur question: full-slit positive-definite analytic counterexamples, conic explicit examples, and rigidity results.

## Current manuscript draft (10 December 2026)

Latest exposition revision: the abstract, introduction, and post-corollary discussion explicitly stress that the strict Bao–Robles bound is sharp. Their strong-convexity criterion in §2.1.2, p. 218, and Schur lemma (Lemma 11, p. 242) were checked directly. The strict norm inequality <1 cannot be replaced by <=1 in the conic setting. Mathematical content and proof unchanged.

Latest exposition revision: the implicit quadratic equation is separately numbered (3), with r=phi F-y^t as (4). Every implicit differentiation explicitly names its equation and the variables held fixed. The base derivative (6) is derived once and reused in normal coordinates. Heefer's conventions and Delta G notation remain unchanged. The AMS draft uses 10pt to retain four pages.

Current notation: $G^\mu=G_0^\mu+\Delta G^\mu$, with $A^\mu{}_\nu=\tfrac12\bar\partial_\nu\Delta G^\mu$. This supersedes the earlier $T^\mu$ notation; Heefer's full-spray convention is unchanged.

Convention update: the manuscript now follows Heefer's thesis equations (1.15), (2.14), (2.32), (2.34), with $\ddot x^\mu+G^\mu=0$, $N^\mu{}_\nu=\tfrac12\bar\partial_\nu G^\mu$, $G=G_0+\Delta G$, and $A^\mu{}_\nu=\tfrac12\bar\partial_\nu\Delta G^\mu$. The curvature identity and Einstein coefficient are unchanged.

**[Revised all-signatures conic Randers paper (LaTeX)](manuscripts/ricci-schur-general.tex).** Author chose to present just the general Poisson construction, with detailed coordinate proof, notation $y^t$, and spray difference $\Delta G^\mu$. The original uploaded PDF remains unchanged and is not in GitHub; the revised PDF was compiled locally and is delivered in chat. The full-slit project is separate from this paper.

## PW follow-up (11 December 2026)

[Exact vacuum PW reduction for the Poisson–Randers construction](research/FINSler-RICCI-SCHUR-POISSON-PW-OBSTRUCTION.md): in dimension four the entire untwisted and twisted family can satisfy vacuum PW only with Ric=0. Derived full scalar residual, exact necessary/sufficient conditions, and mixed-signature examples with nonzero mean Landsberg but Ric-flat. No variable-Einstein-coefficient PW solution in this family. This is a separate investigation; manuscript unchanged. Exact rational jet checks executed in both definite transverse signatures, constant and variable twist. Independent review pending.

## Current priority — read first

**[Consolidated handoff](HANDOFF.md)** — current objective, exact nonlinear full-slit candidate, ruled-out ansätze, next steps, review status, and manuscript/PDF status.

Find the simplest exact nonlinear counterexample to Ric_L = lambda(x)L with nonconstant lambda, preferably an elementary closed-form full-slit metric in any signature or dimension >= 3. Do not prioritize flag curvature, completeness, compactness, distance geometry, or PW cosmology.

**Best current constructive candidate:** [Dimension-three direct integral iteration](research/FINSler-RICCI-SCHUR-DIRECT-INTEGRAL-COUNTEREXAMPLE.md), supported by the [general analytic existence argument](research/FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md). No elementary finite formula yet; independent mathematical review and literature priority audit pending.

**Latest negative result:** [Nonreversible rational/log-rational spherical obstruction](research/FINSler-RICCI-SCHUR-NONREVERSIBLE-RATIONAL-OBSTRUCTION.md). Next: nonspherical or genuinely nonrational algebraic ansätze.

**Separate manuscript:** [Revision suggestions](manuscripts/ricci-schur-conic-revision-suggestions.md) and [archive manifest](manuscripts/README.md). Original PDF not yet uploaded.

## Research archive

**Latest main result:** [Full-slit positive-definite counterexamples by analytic implicit function theorem](research/FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md). For every n ≥ 3 and any analytic radial Einstein coefficient, a local-in-base reversible Finsler metric regular in every nonzero direction is constructed. Mathematical proof and executed symbolic checks; independent review and literature priority audit pending.

- [Explicit four-dimensional examples](research/FINSler-RICCI-SCHUR-EXPLICIT-4D.md)
- [Einstein product construction](research/FINSler-RICCI-SCHUR-PRODUCT-CONSTRUCTION.md)
- [Conic existence in all dimensions n ≥ 3](research/FINSler-RICCI-SCHUR-CONIC-COUNTEREXAMPLES.md)
- [Five-dimensional Lorentzian example](research/FINSler-RICCI-SCHUR-EXPLICIT-LORENTZIAN.md)
- [Full-slit obstructions](research/FINSler-RICCI-SCHUR-FULL-SLIT.md)
- [Four-dimensional null-jet rigidity](research/FINSler-RICCI-SCHUR-NULL-JET-RIGIDITY.md)
- [Critical Randers navigation and rescaled geometry](research/FINSler-RICCI-SCHUR-CRITICAL-NAVIGATION.md)
- [Tang–Yu comparison and independent curvature derivation](research/FINSler-RICCI-SCHUR-TANG-YU-COMPARISON.md)
- [Accelerating isotropic Ricci–Schur cosmologies and regular-null obstruction](research/FINSler-RICCI-SCHUR-COSMOLOGY.md)
- [Near-quadratic Einstein cosmologies with varying coefficient](research/FINSler-RICCI-SCHUR-NEAR-QUADRATIC-COSMOLOGY.md)
- [Prescribed-expansion Einstein cosmologies including the comoving axis](research/FINSler-RICCI-SCHUR-MOMENTUM-EVOLUTION.md)
- [Closed-form search and convergent quadratures for cosmological profiles](research/FINSler-RICCI-SCHUR-CLOSED-FORM-SEARCH.md)
- [Accelerating FLRW-like PW solutions with variable cosmological coefficient](research/FINSler-PW-VARIABLE-LAMBDA-FLRW.md)
- [Explicit cubic expansion of the tuned PW cosmology](research/FINSler-PW-FLRW-CUBIC-EXPANSION.md)
- [Broad-cone PW cosmology and regular-null rigidity](research/FINSler-PW-BROAD-CONE-RIGIDITY.md)
- [Quantitative full-slit construction and independent audit](research/FINSler-RICCI-SCHUR-FULL-SLIT-QUANTITATIVE.md)
- [Explicit full-slit metric by Jacobi functions and recursive quadratures](research/FINSler-RICCI-SCHUR-FULL-SLIT-QUADRATURES.md)
- [Simple dimension-three exact counterexample by a direct integral iteration](research/FINSler-RICCI-SCHUR-DIRECT-INTEGRAL-COUNTEREXAMPLE.md)
- [Unified critical Randers Poisson construction in all dimensions and signatures](research/FINSler-RICCI-SCHUR-POISSON-RANDERS.md)
- [Conic Randers manuscript revision suggestions](manuscripts/ricci-schur-conic-revision-suggestions.md)
- [Manuscript archive and PDF checksum](manuscripts/README.md)
- [Brinkmann lift and twisted critical Randers counterexamples](research/FINSler-RICCI-SCHUR-BRINKMANN-LIFT.md)
- [Complete three-dimensional critical Randers conformal classification](research/FINSler-RICCI-SCHUR-3D-CONFORMAL-CLASSIFICATION.md)
- [Higher-dimensional flat conformal critical Randers classification](research/FINSler-RICCI-SCHUR-HIGHER-DIMENSION-CONFORMAL-CLASSIFICATION.md)
- [Geodesically complete and compact critical Randers counterexamples](research/FINSler-RICCI-SCHUR-COMPLETE-COMPACT.md)
- [Complete and compact critical Randers examples with uniformly positive Einstein coefficient](research/FINSler-RICCI-SCHUR-POSITIVE-COMPLETE.md)
- [Complete positive critical Randers example on an invariant convex cone with finite separating distance](research/FINSler-RICCI-SCHUR-INVARIANT-CONVEX-CONE.md)
- [Simple complete untwisted critical Randers counterexamples with uniformly positive flag curvature](research/FINSler-RICCI-SCHUR-POSITIVE-FLAG.md)
- [Simple full-slit axial data and low-degree closed-form obstructions](research/FINSler-RICCI-SCHUR-SIMPLE-FULL-SLIT-AXIAL-DATA.md)
- [Obstruction to all reversible spherical rational angular profiles](research/FINSler-RICCI-SCHUR-RATIONAL-ANGULAR-OBSTRUCTION.md)
- [Rational and logarithmically rational spherical obstruction without reversibility](research/FINSler-RICCI-SCHUR-NONREVERSIBLE-RATIONAL-OBSTRUCTION.md)
- [Latest research handoff](research/HANDOFF-2026-12-10-finsler-schur-nonreversible-rational.md)
- [Reversible rational angular handoff](research/HANDOFF-2026-12-10-finsler-schur-rational-angular.md)
- [Simple full-slit axial data handoff](research/HANDOFF-2026-12-10-finsler-schur-simple-full-slit.md)
- [Positive flag handoff (not current research priority)](research/HANDOFF-2026-12-10-finsler-schur-positive-flag.md)
- [Invariant convex cone handoff](research/HANDOFF-2026-12-10-finsler-schur-invariant-cone.md)
- [Uniformly positive complete handoff](research/HANDOFF-2026-12-10-finsler-schur-positive-complete.md)
- [Completeness and compactness handoff](research/HANDOFF-2026-12-10-finsler-schur-complete-compact.md)
- [Higher-dimensional conformal handoff](research/HANDOFF-2026-12-10-finsler-schur-higher-conformal.md)
- [Three-dimensional conformal handoff](research/HANDOFF-2026-12-10-finsler-schur-3d-conformal.md)
- [Brinkmann handoff](research/HANDOFF-2026-12-10-finsler-schur-brinkmann.md)
- [Poisson Randers handoff](research/HANDOFF-2026-12-10-finsler-schur-poisson-randers.md)
- [Previous research handoff](research/HANDOFF-2026-12-10-finsler-schur-direct-integral.md)
- [Quadrature construction handoff](research/HANDOFF-2026-12-10-finsler-schur-full-slit-quadratures.md)
- [Quantitative full-slit handoff](research/HANDOFF-2026-12-10-finsler-schur-full-slit-quantitative.md)
- [Full-slit existence handoff](research/HANDOFF-2026-12-10-finsler-schur-full-slit-existence.md)
- [Broad-cone PW handoff](research/HANDOFF-2026-12-10-finsler-schur-pw-broad-cone.md)
- [Cubic PW expansion handoff](research/HANDOFF-2026-12-10-finsler-schur-pw-cubic.md)
- [PW cosmology handoff](research/HANDOFF-2026-12-10-finsler-schur-pw-cosmology.md)
- [Closed-form search handoff](research/HANDOFF-2026-12-10-finsler-schur-closed-form.md)
- [Momentum evolution handoff](research/HANDOFF-2026-12-10-finsler-schur-momentum.md)
- [Near-quadratic handoff](research/HANDOFF-2026-12-10-finsler-schur-near-quadratic.md)
- [Cosmology handoff](research/HANDOFF-2026-12-10-finsler-schur-cosmology.md)
- [Previous research handoff](research/HANDOFF-2026-12-10-finsler-schur-tang-yu.md)
- [Navigation handoff](research/HANDOFF-2026-12-10-finsler-schur-navigation.md)
- [Product construction handoff](research/HANDOFF-2026-12-10-finsler-ricci-schur-products.md)
- [Historical handoff: finsler-ricci-schur-explicit-4d](research/HANDOFF-2026-12-10-finsler-ricci-schur-explicit-4d.md)
- [Historical handoff: finsler-ricci-schur-full-slit](research/HANDOFF-2026-12-10-finsler-ricci-schur-full-slit.md)
- [Historical handoff: finsler-ricci-schur-null-jets](research/HANDOFF-2026-12-10-finsler-ricci-schur-null-jets.md)
- [Historical handoff: finsler-ricci-schur](research/HANDOFF-2026-12-10-finsler-ricci-schur.md)
- [Symbolic audit scripts](research/scripts/)

The earlier conic counterexamples are not full-slit regular; the new spherical construction addresses full-slit regularity in positive signature on a local base ball. No elementary closed form or global completeness is claimed. Literature priority is not established, and the mathematical derivations and symbolic checks are not Lean formalizations. The original source is [LeanProject at the migration snapshot](https://github.com/Sjorszini/LeanProject/tree/0cba675bfd43afea3f2be5dc2e0c0e78801e40a5). Unrelated Einstein–Killing and Pfeifer–Wohlfarth research remains there.


## 12 December 2026 — Short full-slit proof

The [standalone paper](manuscripts/ricci-schur-majorant.tex) constructs the regular dimension-three example with Einstein coefficient |x|² by recursive quadrature. Unequal weights make the leading equation diagonal and a scalar majorant proves convergence. See the [audit and reproduction notes](research/FINSler-RICCI-SCHUR-MAJORANT-AUDIT.md) for the comparison with the earlier proof, corrected axial assertion and new checks. A [separate obstruction](research/FINSler-RICCI-SCHUR-DUAL-RATIONAL.md) excludes rational squared radial momentum graphs in the reversible spherical class. A finite elementary formula and independent human review remain open.

## 12 December 2026 — Elementary convergence and geometric cross-check

The [revised two-page proof](manuscripts/ricci-schur-elementary.tex) bounds the finite partial sums directly. No implicit function theorem is needed. The [Jacobi-field calculation](research/FINSler-RICCI-SCHUR-JACOBI.md) recovers the trace independently and checks the leading averaged Schur identity. The [axial summation note](research/FINSler-RICCI-SCHUR-AXIAL-LIMITS.md) proves the first normalized axial coefficient for Lambda(u)=u is non-Liouvillian and tests a different source with two rational coefficients. The [two-radical and fixed-shape note](research/FINSler-RICCI-SCHUR-TWO-RADICALS.md) records two more restricted obstructions. These limits leave open finite formulas in other classes. Independent human review is pending.
