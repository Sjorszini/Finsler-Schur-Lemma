# Rational and logarithmically rational spherical profiles: obstruction without reversibility

10 December 2026. Continue the search for the simplest exact nonlinear full-slit counterexample. This extends the preceding rational angular obstruction to the unsquared angular variable, without reversibility. It also excludes exponential and fixed-power rational profiles under the stated logarithmic derivative condition. No new elementary counterexample found; nonspherical candidates remain outside this result.

## Proposition

Let n>=3, u=|x|², r=|y|, z=x·y/r, w=u-z², and L=r² f(u,z) be positive definite on the full slit bundle over a spherical ball or annulus. Suppose f is rational in z with analytic radial coefficient functions and satisfies Ric_L=Lambda(u)L. Then Lambda is constant.

In fact on the nonzero-coefficient region the metric is either Riemannian or a regular Randers metric. The same constancy conclusion holds if instead the logarithmic derivatives p=f_z/f and q=f_u/f are rational in z with analytic radial coefficients, for positive real analytic f. No axial normalization or reversibility assumed. These statements concern positive definite spherical metrics, not all rational Finsler metrics.

## 1. Exact formulas in the unsquared angle

Write e=y/r, X=x-ze. Then the canonical half-spray G=r²(Ae+BX) is given by

    D=1-z p/2+w(2 p_z+p²)/4,
    B=[p_z+p²/2+2z p_u+z p q-2q]/(4D),
    A=(p+2z q)/4-w p B/2.

All derivatives in this note are in independent variables u,z. For derivation, in the e,X/sqrt(w) plane the fundamental tensor is [[f, sqrt(w) f_z/2],[sqrt(w) f_z/2, f-z f_z/2+w f_zz/2]], with determinant f² D. The spray equation has right hand side 4gG/r²=(f_z+2z f_u)e+(f_zz+2z f_uz-2f_u)X. Invert this block.

Define J=(n+1)A-(n-1)zB+w B_z. The exact reduced Ricci formula is

    R=Ric_L/r²
     =2(A_z+2z A_u+2w B_u+(n-1)B)-J_z-2z J_u
       +2(AJ+wB J_z)-4A²-4wB(A_z-B)
       -(A-zB+wB_z)²-(n-2)(A-zB)².

This follows from the same invariant divergence and vertical derivative block as the even-angle formula in FULL-SLIT-EXISTENCE.md, with base derivative at fixed w now equal to partial_z+2z partial_u and angular derivative at fixed u equal to partial_z. The computation was also checked in full coordinates for a nonreversible polynomial f; see audit below.

## 2. Finite angular poles and infinity

Work on a generic radial interval in Lambda!=0, avoiding discrete exceptional parameters as in the earlier rational obstruction. A moving finite pole z=P(u) of f has local form t^k h(u,z), t=z-P(u), k<0 and h analytic nonzero. Full-slit positivity and regularity ensure w!=0 there, since z=±sqrt(u) are real admissible directions. The logarithmic derivatives satisfy p=k/t+O(1), q=-k P'/t+O(1). Then

    D=w k(k-2)/(4t²)+O(t^-1),
    B=(1-2zP')/(2w)+O(t),
    residue of A = k(1-2zP')/4 - w k B|_(t=0)/2 = 0.

Thus both spray functions are holomorphic at the moving pole, and R cannot have the pole of Lambda f. This excludes every finite pole of f. The identical argument also applies at a simple zero of f (k=1) provided w!=0.

For a polynomial f=c(u)z^m+O(z^(m-1)), m>2, we have p=m/z+O(z^-2), q=c'/c+O(z^-1) and D=1-m²/4+O(z^-1). Thus B=O(1), A=O(z), J=O(z); all u derivatives preserve these bounds and z derivatives reduce the Laurent order. The exact formula gives R=O(z²). This contradicts R=Lambda f with m>2. Only polynomial degrees <=2 remain.

## 3. Odd polynomial cases are impossible unless regular Randers

Write f=a(u)+b(u)z+c(u)z² (c can vanish). If b=0 on the interval, L is Riemannian. If b!=0 and the quadratic discriminant b²-4ac vanishes identically, then positivity implies f=c(z-P)², c>0, with its double root P strictly outside the physical interval [-sqrt(u),sqrt(u)]. The positive square root F= sqrt(L) is a regular Randers metric: locally choose the sign so F= sqrt(c)|P| r ± sqrt(c) x·y. Its beta norm is sqrt(u)/|P|<1. The classical Bao–Robles Schur lemma applies (Ricci and Flag Curvatures in Finsler Geometry, 2004, Lemma 11, p. 242, https://library.slmath.org/books/Book50/files/06BR.pdf; actual page inspected in this turn).

Otherwise f has only simple zeros and b!=0, b²-4ac!=0. At its zeros A and B are holomorphic by section 2. At any other finite pole of B, necessarily w!=0 and f!=0, since the endpoints z=±sqrt(u) are regular real directions and the zeros of f were already handled. A has at most the same pole order by its defining formula. Suppose B~C t^-k, k>0. Then J~ -k w C t^(-k-1). The leading terms in R come only from 2wB J_z and -(A-zB+w B_z)², giving

    R ~ [2 k(k+1)-k²] w² C² t^(-2k-2)
      = k(k+2) w² C² t^(-2k-2).

Every other term has lower pole order, including the u derivatives at a moving pole (each raises the order by at most one). This is impossible because the right hand side Lambda f is polynomial. Thus B is polynomial in z. It is bounded at infinity: for degree one this follows from D->3/4, and for degree two with b!=0 from the explicit polynomials below (numerator and denominator of B have degree at most three, denominator degree exactly three). Consequently B=H(u) is independent of z.

With primes denoting u derivatives, the exact expression B=N/(4D0) has

    4D0=4a²+6ab z+4ac u-b² u+3b² z²+2bc z³,
    2N=-4a a'+4ac+4a c' z²-6a'b z-8a'c z²
         -b²-2bb' z²+2bc' z³-4b'c z³.

Here D0=f² D. Comparing coefficients in N=4H D0 gives, from z and the constant term,

    a'=-2Ha,   (b²-4ac)(Hu-1/2)=0.

So H=1/(2u). The z² and z³ equations give b'=-3Hb and c'=-4Hc since b²-4ac!=0 (if c=0, simply use z²). Thus f_u=-(f+z f_z/2)/u. Substitute into the exact spray:

    A=-z/(2u), B=1/(2u).

This is the cylinder spray of the Riemannian metric |y|²/|x|². The exact reduced Ricci scalar is R=(n-2)(u-z²)/u². In particular R vanishes in the radial directions, forcing Lambda=0 there since f>0, contradicting Lambda!=0. In fact this spray cannot satisfy the Einstein equation at all for n>=3.

The generic intervals above suffice: identities between analytic coefficient functions extend over discrete exceptional parameters. If Lambda were nonconstant, there would be an open interval where Lambda and Lambda' are both nonzero, contradicting either the Riemannian or regular Randers Schur lemma on a subinterval. This proves constancy.

## 4. Logarithmically rational extension

If p and q, rather than f itself, are rational in z with analytic radial coefficients, the exact formulas make R rational in z with such coefficients. On Lambda!=0 the Einstein equation f=R/Lambda makes f rational there. Lambda is analytic locally because f is positive analytic and Ric/L is evaluated at any fixed local analytic admissible velocity. Apply the preceding proposition. For example f=h(u,z)^k with fixed real k and positive rational h, or f=exp(h(u,z)) times a finite product of fixed real powers of positive rational profiles, all have rational logarithmic derivatives. They cannot provide a full-slit spherical counterexample even when the profiles are nonreversible. This does not cover general algebraic functions with logarithmic derivatives on a branched covering, e.g. sums of unrelated radicals.

## Checks and limitations

Actually executed in the local container: symbolic moving-pole limit and residue, highest-pole curvature coefficient, exact coefficient equations for degree-one and degree-two f, forced cylinder spray and Ricci formula. Also tested f=1+u/5+z/7+uz/13+z²/11 against the full-coordinate canonical spray equation and full-coordinate Ricci differentiation at x=(1/3,1/4,1/5), y=(2,2,1); exact symbolic equality, Ric approximately -5.67165740001. These checks are independent of reversibility and the reduced curvature expression agrees with full-coordinate differentiation of the checked spray. Script retained. Checked Bao–Robles Lemma 11 directly in source. No nonspherical ansatz tested in this turn, no new elementary metric, independent review, formal verification or priority claim. Earlier analytic existence proof remains the best current full-slit candidate. Next focus should leave the rational/log-rational spherical class rather than add completeness or flag-curvature properties.
