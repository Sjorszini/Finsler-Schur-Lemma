# Revision suggestions for "The Ricci–Schur lemma fails for conic Randers metrics"

10 December 2026. Review of the author's uploaded three-page PDF (original filename ricci-schur-conic(1).pdf). These are proposed edits, not changes to the author's actual PDF.

## Recommended direction

The current note is clear and economical. Its most significant feature is the sharpness of the Bao–Robles regularity assumption. Preserve the title, the one-ray domain result, and the elementary three-dimensional example. Strengthen the theorem to all harmonic transverse conformal factors, and add the unified Poisson family rather than the older curved-product construction with a dimension-five exception. Alternatively make the unified identity the main theorem and deduce the three-dimensional result as a corollary. The direct proof is short. Full proof and computational verification: [Poisson Randers construction](../research/FINSler-RICCI-SCHUR-POISSON-RANDERS.md).

## Suggested abstract (if strengthening the main theorem)

We show that the regularity hypothesis in the Einstein–Randers Schur theorem is sharp by constructing positive-definite conic Randers metrics whose Einstein coefficient has nowhere-vanishing differential and whose domain omits precisely one ray in each tangent space. In dimension three we characterize the Einstein conformal deformations of the critical Randers norm $|y|+y^t$ by conformal factors independent of $t$. More generally, in any dimension and signature, we exhibit a family of critical Randers metrics whose Einstein coefficient is given by the Laplacian of a positive function on a Ricci-flat background.

If retaining Theorem 1 without the harmonic extension, use the original abstract and append: "We also give a unified construction of analogous counterexamples in arbitrary dimension and signature."

## Introduction

Insert after the discussion of Bao–Robles:

Our example shows that the regularity hypothesis $\|\beta\|_\alpha<1$ in the Einstein–Randers Schur theorem is sharp: the conclusion already fails at the critical value $\|\beta\|_\alpha=1$, where strong convexity is lost along precisely one ray in each tangent space.

Tang–Yu's Theorem 5.1 concerns a prescribed constant Ricci curvature; it does not exclude base-dependent Einstein coefficients in the critical case. Avoid any claim about their auxiliary scalar c being the Einstein coefficient. The example is not a counterexample to the regular Randers theorem itself.

## Optional stronger three-dimensional theorem

For a smooth function $u(v,x)$ independent of $t$, the conic Randers metric $F_u=e^{2u}(|y|+dt(y))$ is Einstein if and only if $u$ is harmonic in the Euclidean $(v,x)$-plane. In that case
\[
  \operatorname{Ric}=2e^{-4u}|\nabla u|^2 F_u^2.
\]
The original theorem follows by restricting $u$ to depend only on $v$.

Minimal proof edit: in Section 3 define $b=du(y)$, $V=\nabla u$, $D=by+rbE-rPV$, so the manuscript's full spray is $G=2D$. The vertical trace formulas use $|V|^2$ in place of the unit length of the original $V$, while the base derivative terms reduce to $-2rP\Delta u$. Equation (3) becomes
\[
 \operatorname{Ric}/F_u^2=2e^{-4u}\bigl(|\nabla u|^2-(\Delta u)r/P\bigr).
\]
At each base point compare $y=E$ and a fixed nonzero perpendicular vector, even where $\nabla u=0$.

## Suggested all-dimension remark (ready to paste)

\begin{remark}
A unified construction works in arbitrary dimension and signature. Let $(N,\gamma)$ be a Ricci-flat pseudo-Riemannian manifold and let $\phi>0$ be a smooth function on $N$. On $\mathbb R\times N$, set
\[
 F(y)=\frac{\sqrt{dt(y)^2+\phi\,\gamma(y,y)}+dt(y)}{\phi},
\]
where $\gamma$ is pulled back from $N$ and the regular conic domain is defined by positivity of the radicand and numerator. Then
\[
 \operatorname{Ric}=\frac12(\Delta_\gamma\phi)F^2.
\]
In particular, for flat $\gamma$ and a unit coordinate $v$ with $\gamma^{vv}=\varepsilon\in\{1,-1\}$, taking $\phi=v^3$ on $v>0$ gives $\lambda=3\varepsilon v$. In the positive-definite case the domain again excludes precisely one ray.
\end{remark}

Ideally include the short proof, as a proposition instead of a bare assertion: use the identity $\phi F^2-2dt(y)F-\gamma(y,y)=0$, derive the spray difference, and show that its vertical divergence vanishes and the rank-two trace cancels the gradient-square part of the base divergence. The exact proof is recorded in the accompanying research note. No need for a dimension-five exception. The original Euclidean three-dimensional family is contained via $\phi=e^{-2u}$, $\gamma=e^{2u}(dv^2+dx^2)$.

## Smaller presentation details

- In Section 2, the indicatrix describes all admissible rays in positive signature. The complement of one ray is not itself convex as a domain; state the adopted open-conic definition, or note that restriction to a suitable convex subcone also gives a counterexample when a convention requires convex fibers.
- In the existing proof the symbols $r,P$ and the rank-one terms already make the calculation easy to follow; avoid expanding them into coordinates. Keep the manuscript's full-spray convention $\ddot x+G=0$ throughout; the new research proof uses the half-spray and explicitly converts.
- Reserve “arbitrary signature” for regular pseudo-Finsler conic Lagrangians (sign reversal covers negative definite signature). Strong convexity and the single missing ray are specific to positive signature.
- Do not claim a regular full-slit Randers counterexample or a counterexample to the flag-curvature Schur lemma. The earlier separate full-slit non-Randers construction is not needed here.
- If the unified family is included, the main contribution is not merely one counterexample but local prescription of the Einstein coefficient via a linear Poisson equation. Mentioning that feature in the conclusion or abstract is useful.


## Further short improvement: global geodesic completeness

The original example on all of R³ is already geodesically complete, in both affine parameter directions. Along each canonical geodesic both F and the cyclic momentum partial_(y^t)(F²)=2F²/|y| are conserved. Hence |y| is constant, and positivity of F prevents approaching the missing ray at any finite base point. The lifted curve stays in a compact subset of the regular conic domain on every bounded parameter interval, so the smooth geodesic ODE extends indefinitely.

If the Poisson remark is included, a compact example on the flat torus in every n>=3 is obtained by phi=2+cos v, giving lambda=-cos(v)/2. This example is also geodesically complete. See [complete and compact critical Randers counterexamples](../research/FINSler-RICCI-SCHUR-COMPLETE-COMPACT.md) for the conserved-quantity proof in the entire Poisson class. The compact example has nonconstant lambda but not nowhere-vanishing differential.
