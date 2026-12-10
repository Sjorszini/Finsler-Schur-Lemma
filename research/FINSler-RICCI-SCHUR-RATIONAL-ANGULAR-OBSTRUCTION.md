# Rational angular profiles cannot yield reversible spherical full-slit Ricci–Schur counterexamples

10 December 2026. Author prioritizes a simple exact nonlinear full-slit metric, not completeness or flag curvature. This result rules out an entire class of elementary candidates, rather than only finite-parameter ansätze. No new closed-form counterexample obtained.

## Proposition

Let n>=3, let u=|x|², s=(x·y)²/|y|², w=u-s, and let L=|y|² f(u,s) be positive definite and regular on the full slit bundle over a spherical base neighborhood (a ball or annulus). Suppose f is rational in s with coefficients real analytic in u, and satisfies Ric_L=Lambda(u)L. Then Lambda is constant on each connected radial interval.

In fact on any open interval where Lambda!=0, f is affine in s, and L is Riemannian there. No normalization f(u,u)=1 is imposed. The rational assumption means a quotient of polynomials in s with finitely many analytic coefficient functions of u, not merely a pointwise rational representation with uncontrolled degree.

## Proof

Use the already derived exact spherical Ricci formula (see FULL-SLIT-EXISTENCE). To avoid ambiguous differentiation in w,s, here let p=f_s/f and q=f_u/f, both derivatives in the independent variables (u,s). Write

    D=1+(w-s)p+ws(2 p_s+p²),
    B=[2(p-q)+4s(p_s+p_u)+2s p(p+q)]/(4D),
    a=(p+q)/2-w p B.

These are precisely Delta/f² and the spray coefficients of the previous spherical formula, after using partial_w(old)=partial_u, partial_s(old)=partial_u+partial_s. They are rational in the angular variable s. The spray is G=a(x·y)y+B(|y|²x-(x·y)y). For fixed u, the exact normalized Ricci scalar R=Ric_L/|y|² is rational in s. Its identity R=Lambda(u)f on 0<s<u is therefore a rational identity over C.

1. Exclude every finite angular pole. Work locally on a radial interval where the rational representation has fixed degrees and distinct moving pole locations, with fixed multiplicities. Analytic coefficients allow this after discarding a discrete exceptional set: reduce the fraction over the field of meromorphic functions in u, square-free factor the denominator over that field, and avoid zeros and poles of the resulting leading coefficients, discriminants and resultants. Each distinct root then has a local analytic complex branch. If f has a pole of order -k (k<0) at s=P(u), let t=s-P(u). Locally f=t^k h(u,s), h holomorphic and nonzero there. Full-slit regularity excludes P=0 or P=u, since those are admissible real directions. Then

    p=k/t+O(1), q=-k P'/t+O(1),
    p_s+p_u=-k(1-P')/t²+O(1),
    D=ws k(k-2)/t²+O(1/t).

The numerator of B has leading term 2s k(k-2)(1-P')/t², so B is analytic across the moving pole and its value is (1-P')/(2w). Here w and s in the value are evaluated at the pole. In a the possible simple pole cancels, since its residue is k(1-P')/2-w k B=0. Thus a and B, and all their derivatives in the exact Ricci expression, are analytic across the pole. R has no pole there. This contradicts R=Lambda f whenever Lambda!=0.

Consequently on any generic radial interval with Lambda!=0, f is polynomial in s. The argument includes complex poles, even though no such pole need be near the physical angular interval. This is purely a consequence of rational identity and the exact nonlinear spray formula.

2. Exclude polynomial angular degree >=2. If f=c(u)s^m+O(s^(m-1)) with m>=2 and c!=0, then

    p=m/s+O(1/s²), q=c'/c+O(1/s),
    D=1-m²+O(1/s).

The denominator has a nonzero limit, and B and a are bounded as s tends to infinity at fixed u. In more detail B=O(1), a=O(1), and their partial_u derivatives preserve this estimate; partial_s reduces their bounded Laurent series to O(1/s²). Write J=(n+1)a-(n-1)B+2w partial_s B (s differentiation here at fixed u). Then J=O(1). Substitution into the exact Ricci formula gives R=O(s): all linear terms are O(s) or better, and the potentially quadratic term ws B partial_s J is O(1). All other quadratic terms are O(s) or better. Therefore R cannot equal Lambda f with Lambda!=0 and m>=2.

3. The only possible polynomial degree is <=1. Hence f=A(u)+C(u)s and L=A(|x|²)|y|²+C(|x|²)(x·y)², a Riemannian metric. Ordinary Schur in n>=3 forces Lambda locally constant wherever it is nonzero. Analytic continuation of the angular identity f_ss=0 fills in the exceptional radial parameters on each such interval. A smooth nonconstant Lambda would have a point with Lambda!=0 and Lambda'!=0, contradicting this conclusion. Alternatively Lambda' vanishes on the nonzero set and on the interior of its zero set, hence everywhere by continuity. This proves the proposition.

## Actual checks in this follow-up

Local Python/SymPy executions completed:
- symbolic leading Laurent coefficients at a moving angular pole, cancellation of the simple pole of a, and the infinity limit of D;
- exact cancellation of poles of both spray coefficients for the test profile f=(1+u+s)/(1+(s-u/3)^2), which has moving complex poles;
- exact Ricci identity for the Riemannian profiles f=1+s/(1-u) (Lambda=n-1) and f=(1+u)^(-2) (Lambda=4(n-1));
- separate finite-jet searches in dimension three through total degree three of the Ricci ratio: the normalized five-parameter family f=1+a w+w(b w+c s)/(1+d w+e s) has no nonflat solution (Groebner basis [1] after normalization a=1; when a=0, b=29c/24, the next equations force d=e=0 if c!=0, then c=0). The unnormalized affine-over-affine family f=1+(a w+b s)/(1+d w+e s) has no solution for a!=0; if a=0,b!=0 it forces d=e=-b, giving the constant-curvature Riemannian profile above. These checks are superseded conceptually by the general pole argument, but provided an independent finite-order search.

The polynomial/rational finite-ansatz scans used exact arithmetic. For a!=0, the simultaneous algebraic variable dilation (w,s)->(w/a,s/a) normalizes a=1; the Ricci radiality identity is invariant under it. When a=0 and b!=0 in the unnormalized family use b instead. These dilations are algebraic checks, including negative values, not a physical negative base dilation.

## Consequences for the search

The known full-slit analytic metric with Lambda(u)=u cannot have a rational angular profile with analytic radial coefficients. This is consistent with the previously found arctan terms in the alternative rational-source construction. The obstruction does not rule out nonrational profiles, nonreversible metrics, or nonspherical rational metrics. In particular it does not prove a general rational Finsler Schur theorem. It does not depend on completeness or flag curvature.

A related established obstruction: if the canonical spray is rational in velocity, then Ric is rational in velocity, so on Lambda!=0 the Lagrangian itself must be rational in velocity. For m-th root metrics this forces the squared norm to be a quadratic polynomial (unique factorization applied to the polynomial defining the root) or the Einstein coefficient to vanish. This observation is known in the m-th root and almost-rational Finsler literature; see "On Einstein m-th root metrics" (2010), https://www.sciencedirect.com/science/article/pii/S092622450900120X , and "On almost rational Finsler metrics", https://arxiv.org/abs/2101.01764 . Search excerpts were checked in this turn, not full articles. No novelty claim for this standard observation or exhaustive priority check for the new spherical rational obstruction.

The exact analytic full-slit construction from the earlier note remains the best current existence result. For a genuinely simple finite formula, a nonspherical rational metric or nonreversible angular ansatz is a more promising next search than further rational reversible spherical ansätze. The proof of the earlier nonlinear existence theorem still needs independent mathematical review.
