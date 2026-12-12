# Manuscript archive

## Preferred full-slit manuscript and publication draft (12 December 2026)

- [Frozen scalar-majorant proof](ricci-schur-scalar-majorant.tex), commit `3de67158d306d3c4b4d2587a39a4d608f847ba3f`: preferred complete mathematical proof.
- [Publication draft](ricci-schur-publication-draft.tex): separate editorial version with abstract, context, precise Ricci normalization, leading nonquadratic term and bibliography. Author details, compilation of this draft and independent mathematical review remain pending.
- [First-order integral proof](ricci-schur-first-order.tex) and [polynomial iteration proof](ricci-schur-polynomial.tex): alternative proofs of the same normalized solution.
- [Pre-submission audit](../research/FINSler-RICCI-SCHUR-PUBLICATION-AUDIT.md) and [strategy](../research/RESEARCH-STRATEGY-2026-12-12.md).

The new LaTeX sources are archived; the compiled PDFs delivered in chat are not presumed uploaded to GitHub. Do not equate exact symbolic checks with independent human review.


The author's original uploaded manuscript is **The Ricci–Schur lemma fails for conic Randers metrics**, three pages, received 10 December 2026.

- Original filename: `ricci-schur-conic(1).pdf`
- Intended archive filename: `ricci-schur-conic.pdf`
- Size: 321949 bytes
- SHA-256: `f67928f76545668f9bb033e23033d8fcdbab00584ece694044ec2efd6b7d4c28`
- Git blob SHA-1: `7b9cb673051a3cee6c738e03d42125fdd646f106`

The PDF was available in the local analysis container but could not be transferred unchanged to the GitHub connector, which accepts explicit base64 strings rather than local file references. Direct Git access from the container also failed (network DNS unavailable). The PDF is **not yet uploaded**. The intended archive path is recorded so the author can upload the original unchanged using GitHub's upload-file interface. Do not confuse the revision suggestions with the original manuscript.

[Revision suggestions](ricci-schur-conic-revision-suggestions.md) and [unified Poisson construction](../research/FINSler-RICCI-SCHUR-POISSON-RANDERS.md).

## Revised paper

[ricci-schur-general.tex](ricci-schur-general.tex) is the new complete LaTeX manuscript (10 December 2026), replacing the dimension-three-specific main result with the arbitrary-signature general theorem and coordinate proof. It was compiled locally with pdflatex twice, rendered and checked; source Git blob `817ae5476a586a046b12ac0c6ff802d74f86232b` matches the local source. Neither the revised compiled PDF nor the original uploaded PDF is archived as a binary in GitHub. Compile the revised source using `latexmk -pdf ricci-schur-general.tex`. Author details remain blank as in the original draft.

## Full-spray convention revision

Convention update: the manuscript now follows Heefer's thesis equations (1.15), (2.14), (2.32), (2.34), with $\ddot x^\mu+G^\mu=0$, $N^\mu{}_\nu=\tfrac12\bar\partial_\nu G^\mu$, $G=G_0+T$, and $A^\mu{}_\nu=\tfrac12\bar\partial_\nu T^\mu$. The curvature identity and Einstein coefficient are unchanged.
Current source blob `4e0f6f6c12832148c0febed5863f1cb057f65ac3` matches the locally compiled revised four-page PDF. The PDF has not been uploaded to GitHub. Prior half-spray source remains in Git history.

## Spray-difference notation revision

Current notation: $G^\mu=G_0^\mu+\Delta G^\mu$, with $A^\mu{}_\nu=\tfrac12\bar\partial_\nu\Delta G^\mu$. This supersedes the earlier $T^\mu$ notation; Heefer's full-spray convention is unchanged.
Source blob `73d258176eb49e54f8149db81c2e276561fea01e` matches the locally compiled four-page PDF; PDF not uploaded to GitHub.

## Implicit differentiation exposition

Latest exposition revision: the implicit quadratic equation is separately numbered (3), with r=phi F-y^t as (4). Every implicit differentiation explicitly names its equation and the variables held fixed. The base derivative (6) is derived once and reused in normal coordinates. Heefer's conventions and Delta G notation remain unchanged. The AMS draft uses 10pt to retain four pages.
Source blob `9b5e3d5ac0f3f3ee57ef9976e63ddd00285e9976` matches the locally compiled four-page PDF; PDF not uploaded to GitHub.

## Sharpness of the Bao–Robles bound

Latest exposition revision: the abstract, introduction, and post-corollary discussion explicitly stress that the strict Bao–Robles bound is sharp. Their strong-convexity criterion in §2.1.2, p. 218, and Schur lemma (Lemma 11, p. 242) were checked directly. The strict norm inequality <1 cannot be replaced by <=1 in the conic setting. Mathematical content and proof unchanged.
Source blob `2cd0a56a5008a739b3ee4aab50b278205f56006a` matches the locally compiled four-page PDF; PDF not uploaded to GitHub.

## Full-slit proof in thesis notation

[ricci-schur-heefer.tex](ricci-schur-heefer.tex) is the expanded, 12-page elementary proof of the regular full-slit counterexample, using Heefer's thesis conventions for $G^i$, $N_i^j$, and the Ricci contraction. It includes a geometric diagram, the spray calculation, coefficient recursion, and a bounded-partial-sums convergence proof. Source blob `7efc552da21b5eba09d04cf2ab8f058a175c7bfc` matches the locally compiled LaTeX source byte for byte. Compile with `latexmk -pdf ricci-schur-heefer.tex` (or run `pdflatex` twice). The compiled binary PDF was not transferred to GitHub. Independent expert review remains pending.
