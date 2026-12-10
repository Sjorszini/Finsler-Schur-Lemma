# A single integral iteration for the exact three-dimensional full-slit counterexample

10 December 2026. Author asks for the simplest possible exact nonlinear counterexample, specifically allowing a single dimension. We specialize to dimension 3, the smallest nontrivial dimension of the Schur problem. New: a direct integral iteration with no linear-system solve or special function, a sharper contraction bound, exact rational profile coefficients through total degree eight, and two further restricted ansatz obstructions. No finite elementary closed form has been found. The full nonlinear metric is given by the convergent iteration, not by any truncation. No PW imposed.

## 1. Exact metric and iteration

On a small ball in R³, define r=|y|, w=|x|²-(x·y)²/r², s=(x·y)²/r², L=r² f(w,s). Set f_0=1. Use the exact Ricci operator R(f)=Ric_L/r² of the original full-slit note; equivalently, compute the canonical spray for r² f and evaluate its Ricci scalar at y=(1,0,0), x=(sqrt(s),sqrt(w),0). The result is analytic in w,s near the origin. For a known analytic g define a completely explicit integral operator

    I(g)(w,s)=w integral_0^1 integral_0^1 (-log t) v(1-v) g(t w,v² s) dv dt.

The metric is the limit of the following direct iteration:

    f_(k+1)=f_k+I[R(f_k)-(w+s) f_k].

There are no unknown auxiliary functions or differential equations in this formula. It uses only differentiation, rational algebra and two ordinary definite integrals at each iteration. In particular
    I(w^i s^l)=w^(i+1)s^l/[(i+1)²(2l+2)(2l+3)].
The integrals can therefore be omitted in a Taylor-polynomial implementation, using just this coefficient rule.

The iteration converges analytically on a neighborhood of (0,0). Its limit is an exact full-slit positive-definite reversible Finsler metric F=|y| sqrt(f), satisfying Ric_F=|x|² F². A conservative explicit guaranteed base radius is (2*10^-10)^(1/4)/4 = 0.0009401507733. It is not a maximal domain claim. See proof below.

## 2. Short exact convergence proof

Use Y with norm sum |g_jl|/[10^j binom(j+l,j)], and X on h divisible by w with norm ||S h||_Y, where S(w^j s^l)=j²(2l+2)(2l+3) w^(j-1)s^l. Then I=S^-1 is an isometry Y->X. The exact reduced Ricci operator R(1+h):X->Y is analytic near zero, by the weighted graph-algebra argument of FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md. The key primitive maps and their explicitly checked operator bounds are recalled below.

Its derivative D R(1)=mathscr L acts on monomials as
    Lscript(w^j s^l)= -j²(2l+2)(2l+3) w^(j-1)s^l
      +2l(2l-1)[j(2l+3/2)+l] w^j s^(l-1)
      -l(l-1)(2l-1)(2l-3) w^(j+1)s^(l-2).
Terms with negative exponents have zero coefficient and are omitted. For the B and C terms the relative coefficient norms, compared to the diagonal S term, are bounded respectively by 3/10 and 2/100. Indeed the B ratio is
    2(2l-1)[2l+3/2+l/j]/[10(2l+2)(2l+3)] <= (12l²-3)/[10(2l+2)(2l+3)] < 0.3,
and C ratio is
    (j+1)(2l-1)(2l-3)/[100 j(2l+2)(2l+3)] <= 0.02.
Thus ||Id+I Lscript||_(X->X)<=0.32. This is sharper than the dimension-uniform 0.47.

For a real parameter eps define T_eps(h)=h+I[R(1+h)-eps(w+s)(1+h)]. Then T_0(0)=0 and ||D T_0(0)||<=0.32. Analyticity and continuity of its derivative prove the contraction on a sufficiently small closed ball in X for small eps. Start at h=0. At its limit, injectivity of I gives the exact equation R(1+h)=eps(w+s)(1+h). This is a nonlinear fixed-point equation, not an approximation or linearized metric.

Explicit bounds: the graph algebra Z consists of functions with all w partial_i, s partial_i, ws partial_i partial_j derivatives in Y (i,j=w,s, ordered pairs). Its norm is the sum of those norms and the Y norm. The eight primitive maps h, h_w, h_s, s h_ss, s h_sw, ws h_ss, ws h_sw, ws h_ww have X->Z norms <= .91, 9.1, .91, 3.49, 34.9, 1.813, 18.13, 181.3, respectively. Proof: apply the exact monomial norm ratio from the existence note; the 46 distinct monomial derivative types were actually enumerated and bounded in this follow-up. Leibniz gives submultiplicativity of Z, so the exact rational spray coefficients a,B and curvature R are analytic as claimed. On the complex X ball of radius rho=10^-4, the explicit substitution bounds from FINSler-RICCI-SCHUR-FULL-SLIT-QUANTITATIVE.md give ||R||_Y<=20(A0+B0)+28(A0+B0)²<0.103<0.2 (actually recomputed), where A0,B0 are the graph norms of a,B. Let N(h)=R(1+h)-Lscript h. By Cauchy estimates on complex lines, for ||h||<=delta<rho,
    ||N(h)||_Y <= 0.2 (delta/rho)²/(1-delta/rho),
    ||D N(h)|| <= 0.8 delta/rho²/(1-2delta/rho) (2delta<rho).
Choose delta=10^-9 and eps=2*10^-10. Then
    ||T_eps(h)||_X/delta <=0.32+1.1 eps(1+delta)/delta+0.2 delta/rho²/(1-delta/rho)<0.561,
    ||D T_eps(h)|| <=0.32+1.1 eps+0.8 delta/rho²/(1-2delta/rho)<0.401.
This supplies explicit contraction and convergence, not a numerical convergence assumption. The Y norm dominates evaluation at 10|w|+|s|<1. The fundamental tensor is within 500 delta of Id uniformly on |x|<1/4, using the plane block and primitive bounds in the preceding note. It is consequently strongly convex for all nonzero directions, and reversible.

Finally R(f(cw,cs))=c R(f)(cw,cs), and I(g(cw,cs))=c^-1 I(g)(cw,cs). Therefore the iteration stated in section 1 is exactly conjugate to the eps iteration by c=eps^-1/2, in the w,s variables. This proves convergence on the rescaled domain, and the coefficient eps c²(w+s)=w+s. The base radius is eps^(1/4)/4. No need to compute any smallness constants in the short qualitative proof if an unspecified ball suffices.

## 3. Exact coefficients and checks

One iteration gives 1-ws/20-w²/24, and two iterations give the exact degree-two part 1-ws/20-29w²/480. The exact degree-four part is
    7ws³/7200 +1721w²s²/403200 +2003w³s/403200 +44633w⁴/38707200.
New exact degree-six part:
    -11ws^5/1123200 -90287w²s^4/691891200
    -119478283w³s³/373621248000 -858132239w^4s²/5579410636800
    +183883703w^5s/1937295360000 -10574048437w^6/557941063680000.
Using a truncated total-degree-eight rational ring, all coefficients stabilized after eleven updates (twelfth had zero change), and the original full nonlinear Ricci residual vanished exactly through degree seven. These computations were actually executed in this session in the container. Every finite Taylor truncation stabilizes in finitely many updates: on each degree the linear part Id+I Lscript strictly raises w degree, while nonlinear terms of the difference from the fixed point involve higher total degree. This gives another exact polynomial algorithm for the infinite profile; convergence is from section 2, not from finite stabilization.

Actual independent checks in this follow-up: symbolic monomial formula including boundary l=0 and l=1; direct coordinate canonical spray and Ricci from rational four-jets at two rational points for f=1+w/5+s/7+2ws/13-w²/11+s²/19, exact equality with the reduced formula at both points (Ricci approximately -2.95750463646 and -0.800765696654); rational operator constants and contraction inequalities recomputed; exact polynomial iteration through degree eight. Scripts for the iteration and bounds retained. The coordinate test reproduced the earlier independent jet audit script in the container. No Lean or external human review.

## 4. Further finite-form search

In dimension 3 the normalized finite polynomial f=1+c w s+d w² fails for nonzero c even when lambda is unspecified: axial Ric gives lambda(s)=-4 c s(3 c s²+5)/(1+c s²)². The coefficient of w in R/f-lambda(w+s) is
    -(3c^4s^6-199c³s^4+200c²d s^4+345c²s²-352cd s²-29c+24d)/(1+c s²)³.
At s=0 forces d=29c/24; the s² coefficient is then nonzero for c!=0.

More generally the normalized composition f=g(w b(s)) with analytic g,b cannot produce nonconstant lambda in dimension 3. If g'(0)=0 or b≡0, b_1=0 and axial Ric gives lambda≡0. Absorb g'(0) into b, set g'(0)=1. If b(0)=0 and its first nonzero term is c s^m, m>=1, the leading f-1=c w s^m. The w s^(m-1) and s^m coefficients of Lscript have opposite sign, incompatible with lambda(w+s) at that degree. If b(0)!=0, use simultaneous analytic dilation of w,s to normalize it to 1 (negative dilation is an algebraic identity of the reduced equation and still yields a positive metric near the origin). Write g=1+z+g2 z²+..., b=1+c1 s+..., and impose that R/f depends only on u=w+s by matching homogeneous coefficients. Exact symbolic truncation and elimination through degrees 1,2,3,4 gives two necessary polynomial conditions on g2:
    817824 g2³-7765600 g2²+13166839 g2-4288768=0,
    300730853376 g2^4-3746999585088 g2³+8976424394332 g2²-6584735372056 g2+1494683427493=0.
Their gcd is 1, so no such analytic composition exists. Actual computation includes the special power ansatz (1+w b(s)/k)^k; constraints through degrees two and three are already coprime. This is not a general impossibility result for two-variable rational or algebraic profiles.

A different simple ansatz on a punctured ball is also impossible: any full-slit strongly convex spherical metric L=|x|^(2h)|y|² p((x·y)²/(|x|²|y|²)) with p analytic and h constant has Ricci zero along radial directions. Indeed unit-speed radial geodesics have d tau/dr=sqrt(p(1)) r^h, and the transverse rotational Jacobi fields have length B=r^(h+1) sqrt(p(1)-p'(1)). The rotational stabilizer makes normalized screen vectors parallel. B is affine in tau if h!=-1 and constant if h=-1, hence Ric=- (n-1) B''/B=0 on the radial rays. The Einstein equation forces lambda≡0. This geometrically excludes homogeneous-base angular-only ansätze without a symbolic search.

## 5. Status

The main exact construction is simpler than the prior abstract inverse or Jacobi/quadrature coefficient recursion. It consists of a single explicit double-integral iteration with an elementary kernel and standard Ricci operator, and provides an exact dimension-three full-slit counterexample. No finite elementary closed form found. Literature search actually used in this follow-up: Villaseñor arXiv:2304.08933, Bao–Robles Ricci and flag curvatures in Finsler geometry, and Shen–Yu arXiv:1307.0346, spherically symmetric curvature reduction arXiv:1202.4543. Search results support the general problem and known restricted results; no full-text priority audit or external human review. Next: if finite closed form remains elusive, the direct integral iteration and short contraction proof should be the preferred presentation of the exact counterexample.
