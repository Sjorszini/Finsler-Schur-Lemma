# Research handoff — start here

## Current decision — 12 December 2026 (supersedes historical priorities below)

Read the [frozen scalar-majorant proof](manuscripts/ricci-schur-scalar-majorant.tex), [research strategy](research/RESEARCH-STRATEGY-2026-12-12.md), [pre-submission audit](research/FINSler-RICCI-SCHUR-PUBLICATION-AUDIT.md), and [publication draft](manuscripts/ricci-schur-publication-draft.tex) first.

The main candidate constructs a reversible analytic full-slit metric on a small ball in dimension three with Ric = |x|² F², by a scalar recursion and an elementary one-variable majorant. The fresh audit found no error in the frozen mathematical proof: exact checks through ordinary degree 12, direct full-coordinate checks at generic/radial/orthogonal/central directions, and arbitrary-jet agreement with Mo–Zhou's Ricci formula. These are not independent human review. The new manuscript source is a pre-submission editorial draft, not a compiled or submitted paper. Keep the frozen source unchanged.

Do not resume routine closed-form scans or extension results. The final focused search produced the [closed-one-form rigidity result](research/FINSler-RICCI-SCHUR-CLOSED-ONE-FORM-RIGIDITY.md). Next steps: independent human audit of geometry and convergence, full literature-priority check (including the inaccessible 2026 almost Ricci soliton article noted in the audit), author approval of the paper. Keep the conic Randers paper separate.


Last consolidated: 10 December 2026. Research snapshot before this handoff: `a8018f77dd0bc30a2a65ecc27cebbc437c10f537`.

## Current manuscript (author's latest decision)

Latest exposition revision: the abstract, introduction, and post-corollary discussion explicitly stress that the strict Bao–Robles bound is sharp. Their strong-convexity criterion in §2.1.2, p. 218, and Schur lemma (Lemma 11, p. 242) were checked directly. The strict norm inequality <1 cannot be replaced by <=1 in the conic setting. Mathematical content and proof unchanged.

Latest exposition revision: the implicit quadratic equation is separately numbered (3), with r=phi F-y^t as (4). Every implicit differentiation explicitly names its equation and the variables held fixed. The base derivative (6) is derived once and reused in normal coordinates. Heefer's conventions and Delta G notation remain unchanged. The AMS draft uses 10pt to retain four pages.

Current notation: $G^\mu=G_0^\mu+\Delta G^\mu$, with $A^\mu{}_\nu=\tfrac12\bar\partial_\nu\Delta G^\mu$. This supersedes the earlier $T^\mu$ notation; Heefer's full-spray convention is unchanged.

Convention update: the manuscript now follows Heefer's thesis equations (1.15), (2.14), (2.32), (2.34), with $\ddot x^\mu+G^\mu=0$, $N^\mu{}_\nu=\tfrac12\bar\partial_\nu G^\mu$, $G=G_0+\Delta G$, and $A^\mu{}_\nu=\tfrac12\bar\partial_\nu\Delta G^\mu$. The curvature identity and Einstein coefficient are unchanged.

The author chose the single general critical Randers/Poisson theorem as the paper, in arbitrary signature on a pseudo-Riemannian transverse background. Use the [revised LaTeX draft](manuscripts/ricci-schur-general.tex), with coordinate proof, $y^t$ not $a$, and spray difference $\Delta G^\mu$. It compiles to four pages, preserves the original references and includes the example $\phi=v^3$. No flag curvature, completeness, or full-slit series in this paper. Independent review and literature priority audit are still pending. Revised PDF delivered locally, not uploaded; original PDF remains unchanged. The separate ongoing research objective below is retained for later work.

## PW follow-up (11 December 2026)

[Exact vacuum PW reduction for the Poisson–Randers construction](research/FINSler-RICCI-SCHUR-POISSON-PW-OBSTRUCTION.md): in dimension four the entire untwisted and twisted family can satisfy vacuum PW only with Ric=0. Derived full scalar residual, exact necessary/sufficient conditions, and mixed-signature examples with nonzero mean Landsberg but Ric-flat. No variable-Einstein-coefficient PW solution in this family. This is a separate investigation; manuscript unchanged. Exact rational jet checks executed in both definite transverse signatures, constant and variable twist. Independent review pending.

## Current objective (author's explicit priority)

Find the simplest possible **exact nonlinear** Ricci–Schur counterexample, preferably an elementary closed-form metric regular on all of TM minus zero. Any signature and a single dimension are acceptable; dimension three is natural but not compulsory. A local base domain suffices. Seek Ric_L = lambda(x) L with d lambda nonzero somewhere (restrict locally if desired). Do not confuse full-slit regularity with a proper conic domain. Do not spend time on flag curvature, completeness, compactness, distance geometry, or PW cosmology unless the author explicitly changes priorities. Linearization is useful only as a tool toward an exact nonlinear result.

## Best current full-slit candidate (not a finite elementary formula)

Read in this order:

1. [Direct integral iteration in dimension three](research/FINSler-RICCI-SCHUR-DIRECT-INTEGRAL-COUNTEREXAMPLE.md) — simplest constructive presentation.
2. [General analytic existence proof](research/FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md) — exact spherical spray and Ricci formula, weighted spaces and nonlinear analyticity, arbitrary analytic radial lambda.
3. [Quantitative estimates](research/FINSler-RICCI-SCHUR-FULL-SLIT-QUANTITATIVE.md) and [quadrature representation](research/FINSler-RICCI-SCHUR-FULL-SLIT-QUADRATURES.md).
4. [Alternative rational source / axial data](research/FINSler-RICCI-SCHUR-SIMPLE-FULL-SLIT-AXIAL-DATA.md).

Notation: r=|y|, s=(x·y)^2/r², w=|x|²-s. L=r² f(w,s), with f(0,s)=1. Let R(f)=Ric_L/r² be the exact rational differential expression in the existence note. In dimension three define I(g)=w integral_0^1 integral_0^1 (-log t) v(1-v) g(tw,v²s) dv dt; on a monomial I(w^i s^j)=w^(i+1)s^j/[(i+1)^2(2j+2)(2j+3)]. Start f_0=1, iterate f_(k+1)=f_k+I[R(f_k)-(w+s)f_k]. The recorded Banach-space proof claims convergence on a common small base ball, yielding exactly Ric_L=|x|² L, positive-definite and reversible in all nonzero velocity directions. A truncation alone is not Einstein. The leading profile is 1-ws/20-29w²/480+... . The derivative of the iteration at zero source is bounded by 0.32 in its weighted norm; the quantitative proof gives a conservative rescaled contraction estimate <0.401.

**Review status:** substantial mathematical arguments and reproducibility scripts are recorded, but no independent human review or Lean formalization; do not describe the conjecture as definitively settled or assert priority without review. The handoff audit verified file presence and links, not the mathematical correctness or execution history of every script. Run scripts afresh and record actual output before claiming successful verification. In particular independently review all derivative-loss estimates, exact curvature identities, contraction bounds and full-slit positivity. No elementary finite expression has yet been obtained.

## What has been ruled out in the spherical search

- [Reversible rational angular obstruction](research/FINSler-RICCI-SCHUR-RATIONAL-ANGULAR-OBSTRUCTION.md).
- [Nonreversible rational and log-rational angular obstruction](research/FINSler-RICCI-SCHUR-NONREVERSIBLE-RATIONAL-OBSTRUCTION.md).
- [Latest detailed dated handoff](research/HANDOFF-2026-12-10-finsler-schur-nonreversible-rational.md).

The recorded arguments use complex angular poles and behavior at angular infinity to exclude rational spherical profiles f(u,z), u=|x|², z=x·y/|y|, with analytic radial coefficients and full-slit positive definiteness; also log-rational f_z/f and f_u/f (including fixed powers and exponentials of rational profiles). This is not a general obstruction to nonspherical or indefinite rational metrics, or to arbitrary algebraic profiles.

**Next steps:** leave the rational/log-rational spherical class. Try genuinely nonspherical rational Lagrangians or simple nonrational algebraic profiles (multiple radicals rather than one fixed power); a different signature is also allowed. Check exact canonical spray, Ricci identity, and determinant on the entire real slit, not just generic velocities or a selected cone. If these attempts fail, prioritize a short, independently checkable proof of the existing convergent construction instead of accumulating peripheral results.

## Separate conic manuscript

The author's three-page note is titled *The Ricci–Schur lemma fails for conic Randers metrics*. Its simple example is F=e^(2v)(|y|+y^t), Ric=2e^(-4v)F², excluding the negative t-ray. This is a different result from the full-slit construction; do not merge the two regularity claims.

- [Manuscript revision suggestions](manuscripts/ricci-schur-conic-revision-suggestions.md).
- [Unified Poisson construction](research/FINSler-RICCI-SCHUR-POISSON-RANDERS.md): F=(sqrt(a²+phi gamma(w,w))+a)/phi, a=dt(y), phi>0, Ric=Ric_gamma(w,w)+(Delta_gamma phi/2)F²; flat transverse gamma gives examples in every dimension and regular conic signatures.
- [Complete three-dimensional conformal classification](research/FINSler-RICCI-SCHUR-3D-CONFORMAL-CLASSIFICATION.md).
- [Higher-dimensional conformal classification](research/FINSler-RICCI-SCHUR-HIGHER-DIMENSION-CONFORMAL-CLASSIFICATION.md).
- [Twisted Brinkmann extension](research/FINSler-RICCI-SCHUR-BRINKMANN-LIFT.md).

The original PDF is **not in GitHub** as of this handoff audit. The [archive manifest](manuscripts/README.md) records its intended path and previously recorded checksums. Binary transfer through the connector was previously blocked; the original PDF should be uploaded unchanged to manuscripts/ricci-schur-conic.pdf. Do not claim it is uploaded until verified. The revision suggestions are present but are not the original PDF.

## Reproducibility and historical archive

All research notes and dated handoffs are retained in [research/](research/); Python/SymPy scripts are in [research/scripts/](research/scripts/). Use the [README index](README.md) for all historical topics. The repository also retains prior cosmology, PW and global conic geometry investigations for reference, but they are not current priorities. The manuscript PDF is the known missing artifact; this audit cannot certify that every ephemeral calculation from every conversation was saved.

Convention: canonical half-spray xddot+2G=0, fundamental tensor g_L=(1/2)L_yy, Ric the two-homogeneous trace of spray curvature. The author's manuscript uses the full spray xddot+G=0; convert factors of two when importing equations. Keep the distinction between F and L=F² and the sign reversal of L in indefinite signature.

Update this root handoff and README whenever a substantial new result changes the research direction. Preserve detailed dated handoffs, proofs and scripts.


## 12 December 2026 — Short full-slit proof

The [standalone paper](manuscripts/ricci-schur-majorant.tex) constructs the regular dimension-three example with Einstein coefficient |x|² by recursive quadrature. Unequal weights make the leading equation diagonal and a scalar majorant proves convergence. See the [audit and reproduction notes](research/FINSler-RICCI-SCHUR-MAJORANT-AUDIT.md) for the comparison with the earlier proof, corrected axial assertion and new checks. A [separate obstruction](research/FINSler-RICCI-SCHUR-DUAL-RATIONAL.md) excludes rational squared radial momentum graphs in the reversible spherical class. A finite elementary formula and independent human review remain open.

## 12 December 2026 — Elementary convergence and geometric cross-check

The [revised two-page proof](manuscripts/ricci-schur-elementary.tex) bounds the finite partial sums directly. No implicit function theorem is needed. The [Jacobi-field calculation](research/FINSler-RICCI-SCHUR-JACOBI.md) recovers the trace independently and checks the leading averaged Schur identity. The [axial summation note](research/FINSler-RICCI-SCHUR-AXIAL-LIMITS.md) proves the first normalized axial coefficient for Lambda(u)=u is non-Liouvillian and tests a different source with two rational coefficients. The [two-radical and fixed-shape note](research/FINSler-RICCI-SCHUR-TWO-RADICALS.md) records two more restricted obstructions. These limits leave open finite formulas in other classes. Independent human review is pending.


## Canonical corrections following the attached-PDF audit

The missing j summation in schur_publication_coordinate_audit.py and the extra factor aa in the quadratic-profile assertion in schur_simple_full_slit_axial_audit.py are now corrected in their original paths. Both scripts pass fresh execution. The divergent-series illustration in ricci-schur-heefer.tex now uses h=t+t²h′. The publication audit corrects its historical execution claim. These fixes do not alter the attached revised PDF's theorem or proof. No mathematical defect in that PDF was found during the adversarial audit, and independent human review remains pending.
