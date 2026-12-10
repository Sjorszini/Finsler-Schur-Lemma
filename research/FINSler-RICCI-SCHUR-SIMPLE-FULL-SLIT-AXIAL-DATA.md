# Simpler full-slit axial data and low-degree ansatz obstructions

10 December 2026. Author explicitly requests focus on the simplest exact nonlinear Ricci–Schur counterexample, preferably full slit, without flag curvature, completeness, compactness or distance questions. This turn returns to the exact full-slit positive-definite spherical construction in dimension 3. No new finite closed form found. We choose a rational Einstein coefficient for which the first angular coefficient is exactly constant, and prove two short restrictions on possible finite formulas.

## 1. Exact full-slit metric with especially simple axial data

Let r=|y|, s=(x·y)^2/r², w=|x|²-s, L=r² f(w,s), with f(0,s)=1. Use the already established analytic existence theorem and direct integral iteration in FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md and FINSler-RICCI-SCHUR-DIRECT-INTEGRAL-COUNTEREXAMPLE.md. In dimension three the axial coefficient b_1(s)=[w]f determines the radial Einstein coefficient exactly by

    M(s)=1+s b_1(s), B0=-M'/M,
    Lambda(s)=2(3B0+2sB0'-s B0²).

Instead of prescribing Lambda(s)=s as in the original construction, choose b_1=1. The source is then the elementary rational function

    Lambda(u)=-2(3+2u)/(1+u)^2.

The previous analytic existence theorem applies to this source (after base scaling to a small ball); the unique analytic normalized solution has b_1=1 identically by uniqueness of the analytic axial Jacobi equation. The resulting exact metric is

    L=|y|² f(w,s), Ric_L=Lambda(|x|²)L.

Its coefficient satisfies Lambda'(u)=4(u+2)/(1+u)^3, nonzero near zero. Restrict to a small ball not meeting x=0 if a nowhere-vanishing differential is desired. The fundamental tensor is positive definite on every nonzero tangent direction on a sufficiently small common base ball, and the metric is real analytic and reversible. This relies on the earlier Banach-space convergence proof, not on a new proof of convergence in this turn.

In fact the direct elementary iteration of the earlier note applies to arbitrary analytic radial source:
    I(g)=w integral_0^1 integral_0^1 (-log t) v(1-v) g(tw,v²s) dv dt,
    f_0=1,
    f_(k+1)=f_k+I[R(f_k)-Lambda(w+s) f_k].
Conjugate by f(w,s)->f(delta² w,delta² s); the scaled source delta² Lambda(delta²(w+s)) tends to zero in the weighted algebra. The earlier contraction proof gives convergence, then undo the scaling. Thus this is a constructive exact expression, not a finite polynomial.

Exact rational computation of the direct iteration truncated at total degree 4 stabilizes after seven updates and gives
    f=1+w-w²/12+w³/30-19 w²s/120
      -649 w^4/24192+257 w³s/630-181 w²s²/2520+O((|w|+|s|)^5).
The Ricci ratio residual vanishes through degree 3 in that calculation. The first nonquadratic term in L is -r²w²/12, so this is not a Riemannian metric.

For comparison with the prior quadrature construction, the exact b_2(s) is elementary. For f_<2=1+w, the spray functions simplify to a=-w/(1+w+s), B=-(1+w)/(1+w+s). Direct differentiation of the exact R gives E_2=[w](Lambda(w+s) f_<2-R(f_<2))=2/(1+s). With x=sqrt(s) and M=1+s, the quadrature equations give
    beta_2=M/(4 x³) [atan x-x/M],
    b_2=-M³/(4s) [3/2-atan(x)/x-(atan x)^2/2-1/(2M)].
The apparent singularities are removable, with b_2=-1/12-19s/120-181s²/2520+O(s³). Both first-order quadrature equations were checked exactly by symbolic differentiation in this turn. No hypergeometric function is needed for these first two angular coefficients. The entire profile remains an infinite convergent series.

## 2. A two-term profile is impossible

Even allowing the Einstein coefficient to be arbitrary, no nonflat normalized analytic profile
    f=1+w b(s)
can satisfy Ric_L=Lambda(w+s)L in dimension 3 near (w,s)=(0,0).

Proof: write b(s)=a+b s+c s²+... (letters on the right denote real coefficients). Put Q=R(f)/f and q_ij=[w^i s^j]Q. Radiality requires q_j,m-j=binom(m,j)q_0,m. Exact symbolic rational arithmetic gives the first three conditions, of degrees one and two:
    -2a²+29b=0,
    2(a³-92ab+87c)=0,
    4a³-9ab+36c=0.
The first two give b=2a²/29 and c=155a³/2523. The last becomes 4702a³/841=0. Thus a=b=c=0.

If b(s) is not identically zero, its first nonzero term is k s^m with m>=1. The leading nonzero term of Q is the linear Ricci operator applied to k w s^m. Its coefficients of s^m and w s^(m-1) have opposite signs: the corresponding factors are -(2m+2)(2m+3) and 2m(2m-1)(3m+3/2). But a radial homogeneous polynomial of degree m is proportional to (w+s)^m, whose two coefficients have the same sign. Contradiction. Analyticity implies b=0 and f=1. This is a restriction on this normalized spherical ansatz only, not a full-slit rigidity theorem.

## 3. No normalized quadratic polynomial profile

Allow also f=1+a w+b ws+c w², with arbitrary radial Lambda. The same coefficient comparison gives
    -2a²+29b-24c=0,
    2a(a²-92b+88c)=0,
    a(4a²-9b-4c)=0.
If a!=0 the first two imply b=19a²/43, c=155a²/344; the last divided by a is -153a²/86, impossible. If a=0, c=29b/24. Then the degree-three condition q_1,2=3 q_0,3 has residual 241b²/3, forcing b=c=0. Hence only f=1 works. This strengthens the earlier exclusion of the special f=1+c ws+d w² to every normalized polynomial of total degree at most two.

## 4. Status

The rational-source construction is a small simplification of the exact full-slit solution, not a new elementary closed form. The earlier example Lambda=|x|² remains simpler as an Einstein coefficient; the new choice is simpler in the angular coefficient b_1. Neither truncation is an exact Einstein metric. The finite-ansatz exclusions narrow the search rather than establish general impossibility. Symbolic computations actually executed this turn in the container: exact truncated rational ring for the two ansätze, rational-source iteration through degree four, full rational curvature for f=1+w, and both b_2 quadrature ODE checks. Reproducible script retained. A fresh literature search returned Villaseñor arXiv:2304.08933 (weakly Landsberg and Ricci-quadratic rigidity) and spherically symmetric curvature literature; no exhaustive priority review. The previous nonlinear existence proof has not received independent human or formal verification. No conic completeness or flag curvature investigations in this turn.
