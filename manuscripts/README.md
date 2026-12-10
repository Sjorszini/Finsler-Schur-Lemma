# Manuscript archive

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
