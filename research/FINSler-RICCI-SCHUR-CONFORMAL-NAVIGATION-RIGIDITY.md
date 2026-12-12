# Conformal navigation: an elementary rigidity argument and nonreversible counterexamples

12 December 2026. Following the author's request to investigate geometric transformations and ODE-defined examples. Use Heefer's thesis conventions: L=F², A=TM_0, g_ij=(1/2) barpartial_i barpartial_j L, C_ijk=(1/2) barpartial_i g_jk, C_k=g^ij C_ijk, xddot^i+G^i=0, N_i^j=(1/2) barpartial_i G^j, Ric=R^i_ij y^j. In particular C_ijk y^i=0. See thesis equations (1.10)--(1.12), (1.15), (2.14), (2.32). This note uses known navigation geometry to obtain a short implication, not a new convergence theorem or a finite elementary counterexample.

## 1. Rigidity of conformal navigation between regular Einstein metrics

Let F be a smooth positive-definite full-slit Finsler norm, and let V be a conformal vector field with F(x,V)<1. Fix the sign convention of Huang--Mo, namely the flow Phi_t satisfies

    F(Phi_t(x), (Phi_t)_* y)=exp(2 sigma_t(x)) F(x,y),
    c(x)=partial_t sigma_t(x)|_(t=0),
    F(x,y/Ftilde(x,y)+V(x))=1.

Thus the new unit indicatrix is the old one translated by -V; the usual positive-wind convention uses W=-V. Assume either (i) F and Ftilde are both Einstein (coefficients not assumed constant), or (ii) F is reversible and Ftilde is Einstein, with no Einstein assumption on F.

**Proposition.** In either case dc=0; moreover F is Einstein and
    lambdatilde=lambda-(n-1)c².
In particular conformal navigation cannot make a variable Einstein coefficient from a Ricci-constant background, nor can it make an Einstein counterexample from a reversible non-Einstein background. No assumption of completeness, analyticity, or reversibility in case (i) is needed. The conclusion also holds locally, on each connected region of strict navigation positivity.

Proof. Let u be F-unit at x, and put y=u-V, so Ftilde(x,y)=1. Huang--Mo's flag-curvature transformation, Theorem 1.1, p.150 of Pacific J. Math. 277 (2015), 149--167, gives after taking the angular trace

    Ric_tilde(x,u-V) = Ric_F(x,u)
        +(n-1)[3 dc(u)-dc(V)-c²] - 2 C_i(x,u) g^{ij}(x,u) partial_j c.  (1)

Here their Cartan torsion A is the F-multiplied Cartan tensor, equal to C_ijk at F=1. The source uses normalized flag curvatures; (1) is written only at unit vectors, so their trace is exactly Heefer's two-homogeneous Ricci scalar evaluated there. The common tangent hyperplane to the translated indicatrices is ker d_y F(x,u). On it the two fundamental tensors are positive scalar multiples: implicit differentiation of the navigation equation gives
    d_y Ftilde = d_y F/(1-d_y F(V))
and, on the tangent hyperplane,
    gtilde_y = g_u/(1-d_y F(V)).
Therefore the same transverse basis can be used to take both flag traces (flag curvature is unchanged by rescaling the transverse vector). The radial contribution to the Cartan trace vanishes by C_ijk u^k=0. Substituting y=u-V into Huang--Mo's bracket 3 dc(y)-c²+2V(c) yields exactly (1).

In case (i), the expression
    3(n-1) dc(u)-2 C_i g^{ij} partial_j c
must be constant over the entire F-unit indicatrix at each x. Suppose dc!=0. At its maximum and minimum on that compact strictly convex indicatrix, dc is proportional to the supporting covector d_y F=g_u(u,.) since F=1. Equivalently g_u^{-1} dc is proportional to u. Thus the mean Cartan term vanishes at both extrema. The maximum of dc(u) is strictly positive and the minimum strictly negative: the origin lies strictly inside the F-unit ball, including in the nonreversible case. This contradicts constancy. Hence dc=0.

In case (ii), subtract (1) at u and -u. Reversibility makes Ric_F and g even and C_i odd, and dc(u) odd. The constant left-hand value lambdatilde cancels, leaving
    3(n-1) dc(u)-2 C_i g^{ij} partial_j c=0
for every F-unit u. The same extremum argument gives dc=0. Substitution into (1) proves that F is Einstein as well. In both cases the stated relation of Einstein coefficients follows, and c is constant on connected components. QED.

The underlying flag formula is published; the short extremal argument is the observation of this note. No exhaustive novelty claim.

Reference checked directly: L. Huang and X. Mo, *On the flag curvature of a class of Finsler metrics produced by the navigation problem*, DOI 10.2140/pjm.2015.277.149, https://msp.org/pjm/2015/277-1/pjm-v277-n1-p06-s.pdf (Theorem 1.1, PDF page index 2; navigation equation (2-2), index 4). Heefer thesis https://sjorsheefer.com/PhDDissertation.pdf, eqs. (1.10)--(1.12), printed p.17.

## 2. Positive application: an entire nonreversible family

Use the established reversible spherical metric of the frozen [scalar-majorant proof](../manuscripts/ricci-schur-scalar-majorant.tex), with Ric=|x|² L on a sufficiently small ball. Since w,s and |y| are invariant under simultaneous O(3) rotations of x,y, the infinitesimal rotations are Killing fields. For example take
    W=omega (x^1 partial_2-x^2 partial_1).
For every real omega, shrink the base ball so F(x,W)<1 (uniformly, since W(0)=0 and F is locally equivalent to the Euclidean norm). Define
    F(x,y-Ftilde(x,y) W(x))=Ftilde(x,y),    Ltilde=Ftilde².
Equivalently the new unit ball is the translation by W of the old one. Strict convexity and smoothness of its boundary are preserved by translation; the origin remains interior. Its Minkowski functional is a regular full-slit Finsler norm: a radial ray meets the translated smooth convex boundary transversely, giving smoothness by the implicit function theorem, and the positive second fundamental form gives a positive fundamental tensor. Real analyticity follows likewise from the analytic implicit equation. The original ball is centrally symmetric, whereas the translated ball has symmetry center W, not zero when W!=0. A bounded convex body cannot have two distinct symmetry centers (composition of the reflections gives a nonzero translation). Thus Ftilde is nonreversible wherever W!=0.

Killing navigation is c=0 in (1), with V=-W, so
    Ric_tilde=|x|² Ltilde
on the entire slit. This is an exact family of new nonreversible counterexamples from the original one, with no additional series or convergence proof. It is not a simpler specification of the original metric and does not construct a variable Einstein coefficient from a Ricci-constant background.

In fact the navigation obstruction explains why standard conformal or homothetic winds are unlikely to solve the primary simplicity problem. Nonconformal navigation on genuinely nonreversible backgrounds and other transformations remain outside the proposition. No claim of independent expert review.
