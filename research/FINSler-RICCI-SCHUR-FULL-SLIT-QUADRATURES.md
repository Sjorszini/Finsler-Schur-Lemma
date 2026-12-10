# Explicit quadratures for the exact full-slit Ricci–Schur counterexample

10 December 2026. Author asks to simplify the exact nonlinear full-slit result as much as possible and find an explicit metric. New: exact axial Jacobi equation, closed special-function expression for the first angular coefficient, and two explicit one-dimensional quadratures for each subsequent coefficient. Convergence is supplied by the already established analytic Banach-space theorem (or quantitative contraction). This is an exact convergent nonlinear construction, not a linearized solution. No finite elementary closed form of the whole metric found.

## 1. Statement

Let n>=3, Lambda real analytic near 0. Write
  s=(x·y)^2/|y|², w=|x|²-s, L=|y|² f(w,s),
  f=1+sum_(j>=1) w^j b_j(s).
All b_j are now constructible using ordinary quadratures, starting with a single linear ODE. On a sufficiently small ball this convergent series is real analytic and positive definite on every nonzero tangent direction, and satisfies Ric_L=Lambda(|x|²)L. The normalization f(0,s)=1 is fixed. For a finite elementary counterexample choose Lambda(u)=u as before, but the metric remains a convergent series, not a finite expression.

Use R(f), a,B,Jbar=z J, ell,Delta from FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md (J without bar in that formula is a spray divergence coefficient; the radial Jacobi function below is named K to avoid confusion).

## 2. Exact first coefficient from radial Jacobi fields

Set b=b_1, M(s)=1+s b(s), B0(s)=-M'/M. At w=0, a=0, B=B0, and the exact curvature identity reduces to
  Lambda(s)=(n-1)(3 B0+2s B0'-s B0²).
This identity also follows geometrically: radial unit-speed rays x=r e, y=e are geodesics since their spray is zero. Rotating such a ray gives transverse Jacobi fields of length K(r)=r sqrt(M(r²)). The isotropy group and metric compatibility give Ric=-(n-1)K''/K along the rays. Accordingly
  K''+Lambda(r²) K/(n-1)=0, K(0)=0, K'(0)=1.
Equivalently M=u² where u(0)=1 is the analytic solution of
  4s u''+6u'+Lambda(s)u/(n-1)=0.
The odd analytic K solution is unique; K(r)/r is even analytic. Thus b_1(s)=(K(sqrt(s))²-s)/s² is analytic including s=0.

For Lambda(s)=s,
  K(r)=r * 0F1(;5/4; -r^4/[16(n-1)]),
  b_1(s)=[0F1(;5/4; -s²/[16(n-1)])²-1]/s.
The quotient extends analytically at 0. In n=3,
  b_1=-s/20+7s³/7200-11s⁵/1123200+11s⁷/183306240+O(s^8).
For n=4 the corresponding first four terms are -s/30+7s³/16200-11s⁵/3790800+11s⁷/927987840. This is exact in s, not only the first base Taylor order.

## 3. Two integrals give every remaining coefficient

Suppose b_1,...,b_(j-1) are known, j>=2. Write f_<j=1+sum_(i=1)^(j-1) w^i b_i(s), d_j=n+2j-3, and define the explicit known function
  F_j(s)=[w^(j-1)] { Lambda(w+s) f_<j - R(f_<j) }.
The bracket extracts the indicated Taylor coefficient in w; R is the exact rational differential expression from the original proof. In particular only finitely many w jets are involved at each step.

Adding w^j b_j changes the leading w^(j-1) coefficient of B by
  beta_j=-j/M [b_j+s b_j'+(2j-1)s B0 b_j].
The leading variation of a is of order w^j. The leading variation of J is -d_j beta_j w^(j-1). The coefficient of w^(j-1) in the exact Ricci change is therefore
  d_j [2s beta_j'+(3+(4j-6)s B0) beta_j].
For detail: in the nonlinear curvature terms the w B(-2s J_w) term contributes 4s B0 d_j (j-1) beta_j; the squared plane and transverse terms together contribute -2s B0 d_j beta_j; all other products are higher order. This calculation is at the nonflat, exact axial data, not a perturbation around Euclidean geometry. For j>=2 all terms nonlinear in the new unknown b_j have order higher than w^(j-1). The change in Lambda f likewise has order w^j. Hence the exact triangular equation is
  2s beta_j'+[3-(4j-6)s M'/M] beta_j=F_j/d_j,
  s b_j'+[1-(2j-1)s M'/M] b_j=-M beta_j/j.

Both are linear first-order equations. Their unique analytic solutions are the following nonsingular integral formulas (v is the dummy integration variable):
  beta_j(s)= M(s)^(2j-3)/(2d_j) * integral_0^1 v^(1/2) F_j(s v) / M(s v)^(2j-3) dv,
  b_j(s)= -M(s)^(2j-1)/j * integral_0^1 beta_j(s v) / M(s v)^(2j-2) dv.
These follow from integrating factors s^(3/2) M^(-(2j-3)) and s M^(-(2j-1)). The unit-interval form avoids fractional powers of s and is directly analytic on a complex neighborhood of zero where M!=0. At zero the equations fix beta_j(0)=F_j(0)/(3d_j), b_j(0)=-beta_j(0)/j. No arbitrary integration constants. The integrals are ordinary scalar integrals, not inversion of a PDE. Together with the first Jacobi equation, they are a fully explicit recursive expression for the metric.

The prior exact analytic existence theorem gives a convergent analytic f near (0,0), and its w-Taylor coefficients obey these equations. Uniqueness of the analytic Jacobi solution and of each first-order ODE proves that the constructed coefficients are exactly those of that convergent f. Consequently all orders of the nonlinear equation are satisfied. The quadrature derivation alone is not claimed to establish convergence independently; for convergence retain the prior short Banach-space implicit-function proof (weighted linear inverse plus analytic nonlinear map). The quantitative version supplies a certified ball and contraction if desired, without cluttering the main theorem.

For n=3,Lambda(s)=s, quadratures reproduce b_2=-29/480+1721s²/403200+O(s^4). Together with b_1 and the earlier higher coefficients,
  f=1-ws/20-29w²/480+7ws³/7200+1721w²s²/403200
     +2003w³s/403200+44633w⁴/38707200+O((w+s)^6).
The omitted series converges, and its terms are determined by the displayed integration rule. The finite polynomial alone is not Einstein.

## 4. Search for simpler finite expressions

An analytic normalized f=f(w) with c=f'(0), d=f''(0)/2 has exact axial coefficient
  Lambda(s)=-(n-1)c(3+2cs)/(1+cs)².
The first coefficient of w in R(f)-Lambda(w+s)f is
  -2[c⁴(n-2)s²+2c³(n-2)s+2c²d(n+1)s²+c²(n-2)-13cd(n+1)s+3d(n+1)]/(1+cs)^3.
Its value at s=0 forces d=-c²(n-2)/(3(n+1)). Substitution gives
  -2c³ s(n-2)(cs+19)/(3(1+cs)^3).
Hence n>=3 forces c=0, and the resulting Lambda is identically zero. This excludes every analytic normalized one-variable f(w) with nonconstant Einstein coefficient, not just individual trial functions.

Also tested the two-parameter power ansatz f=(1+w/[k(1+d s)])^k, normalized b_1(0)=1, k!=0 (a nonzero general b_1(0) can be reduced algebraically by a simultaneous variable dilation; this does not treat b_1(0)=0). The first w residual is a rational function of s; its numerator has degree at most four. The constant term gives d=(-5kn+k+3n+3)/(k(11n-4)). The highest coefficient then forces one of k=-(n+1)/(2n-1), k=3(n+1)/(5n-1), k=2(n+1)/(7n-2) for n>=3. In each case the linear coefficient is respectively -10(n-2)(n+1)/(2n-1), -38(n-2)(n+1)/(5n-1), -77(n-2)(n+1)/(7n-2), none zero. Thus this class cannot solve the exact equation. These are restricted ansatz obstructions, not a general theorem excluding finite algebraic or elementary expressions.

## 5. Verification and presentation

Actually executed SymPy: general axial reduction, exact j=2 quadrature operator for arbitrary functions b_1,b_2, general j algebraic curvature variation, hypergeometric coefficient expansion n=3,4, and recovery of b_2 through s² by the integral recurrence. Also executed exact first-w residual for f(w), one-pole, linear and exponential b(s) with f=1+w b(s), and the power ansatz elimination. Scripts retained. The first attempt to differentiate a large unsimplified full symbolic expression timed out; the axial-jet reduction replaced it and completed successfully. No new direct full-coordinate audit or Lean verification (previous audits remain relevant). No finite elementary complete metric, independent human proof review, or exhaustive literature priority claim.

For a short paper: state the local full-slit theorem, derive the spherical Ricci formula, give the weighted Banach-space inverse/analyticity proof (not the quantitative constants), then use the exact Jacobi function and quadrature recursion as the explicit example. Restrict to n=3 and Lambda=|x|² for the main counterexample if brevity is desired; general dimensions and arbitrary radial coefficients follow without substantial extra work. No PW imposed.
