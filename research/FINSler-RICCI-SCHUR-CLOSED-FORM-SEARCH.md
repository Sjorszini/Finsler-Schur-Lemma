# Closed-form search and convergent quadratures for cosmological profiles

10 December 2026. Author asks for closed form of the isotropic velocity profile P. We have not found an elementary formula with nonconstant Einstein coefficient and axis regularity. New results: all coefficients of the exact analytic momentum profile can be constructed by recursive time quadratures; rational velocity profiles are excluded on variable-coefficient intervals; the general temporal Randers ansatz with time-dependent parameters is excluded there as well. These are restrictions on ansatz classes, not an impossibility theorem for all elementary/algebraic profiles. No PW imposed.

## 1. Exact convergent quadrature construction

Use the momentum evolution note, with A the prescribed positive scale factor, H=A'/A, lambda=3 A''/A and all time derivatives at fixed conserved momentum r. E=1+int_0^r (r-s) U(T,s) ds, V=E_r/r, f=E-r E_r. On the common small axis-inclusive cone from that theorem the normalized angular series converges. Introduce w=r², u0=A^-2 and
 U=u0(1+sum_{j>=1} b_j(T) w^j),
 V=u0(1+sum_{j>=1} b_j(T) w^j/(2j+1)),
 f=1-u0 w/2-sum_{j>=1} u0 b_j(T) w^(j+1)/(2j+2).
The exact Einstein equation in logarithmic variables l=log U, m=log V, n=log f is
 lambda f² = R := (3/2)n''-(1/2)l''-m''+(l'^2+2m'^2-3n'^2)/4.
At degree w^j the new b_j enters l with coefficient 1, m with coefficient 1/(2j+1), and does not enter n or f². Since l_0'=m_0'=-2H, the residual at that degree is
 [w^j](R-lambda f²) = C_j - c_j (b_j''+2H b_j'), c_j=1/2+1/(2j+1),
where C_j is computed simply by setting b_j and higher coefficients to zero in the full expression; it depends only on the already determined b_1,...,b_(j-1), A, and their time derivatives. Thus every coefficient satisfies the linear ODE
 b_j''+2H b_j'=S_j, S_j=C_j/c_j.
The exact quadrature solution is
 b_j(T)=b_j(T0)+A(T0)^2 b_j'(T0) int_(T0)^T A(s)^(-2) ds
       +int_(T0)^T A(s)^(-2) int_(T0)^s A(v)^2 S_j(v) dv ds.
For quadratic initial E and first time derivative:
 b_j(T0)=binom(-3/2,j) A(T0)^(-2j),
 b_j'(T0)=-2j H(T0)b_j(T0).
The earlier Banach-space theorem supplies convergence (and uniqueness) on a common small cone, so the quadrature series equals an exact solution, not merely a formal expansion. No new convergence theorem is needed. The full profile is then P(T,q)=-f(T,r)^2 with q=A(T)^2 r² V(T,r)^2, invertible analytically in w around 0 since A² V(T,0)^2=A^-2>0. This is an exact recursive representation by quadratures and analytic inversion, not a finite elementary closed form.

The first source S_1=(27/5) A^-2 H' was verified symbolically. The second coefficient has leading operator -(7/10)(b_2''+2H b_2'), also checked symbolically. The triangular structure follows for all j from the logarithmic identity, without differentiating higher angular jets.

Write P=-1+q+B(T)q²+O(q³). Legendre expansion gives b_1=-(6B+3/2)A^-2; the first equation reduces to B''-2H B'=(2B-2/5)H'. With B(T0)=B'(T0)=0 this yields
 B(T)=(2/5) A(T)^2 int_(T0)^T [H(T0)-H(s)] A(s)^(-2) ds.
Equivalently B=(1/5)(1-A(T)^2/A(T0)^2)+(2/5)H(T0)A(T)^2 int A^-2. For A=T² and T0=1, B=(T^4-4T+3)/15 and lambda=6/T². For de Sitter the unique solution with quadratic initial data is P=-1+q. For other histories the quartic formula is not a full profile. The lambda-CDM history can be substituted directly into the recurrence (no new numerical run for it here).

## 2. Rational velocity-profile obstruction

Here use coordinate speed v=|y_spatial|²/(y^T)², so L=(y^T)^2 p(T,v); normalized q=A²v and rationality in either variable is equivalent. Assume p is a rational function of v with smoothly time-dependent coefficients, regular at v=0, p(T,0)=-1, p_v(T,0)=A²; on a time interval with stable degrees and smoothly varying poles. The proof holds locally wherever those hypotheses hold, including complex poles. Write l=log p only as notation for logarithmic derivatives (no branch needed). Put D=l_v+2v l_vv+v l_v². The spray is G^0=(y^T)^2 U, G^i=y^T y^i V with
 U=[l_T(l_v+2v l_vv)-2v l_v l_Tv]/(4D),
 V=[(l_v+v l_vv)l_T+(1-v l_v)l_Tv]/(2D).
These follow by algebra from the general rotational spray formula, checked symbolically.
At a pole v=v0(T) !=0 of order m>=1, eta=v-v0, p=eta^(-m) times an analytic nonzero unit. Thus l_v=-m/eta+O(1), l_vv=m/eta²+O(1), l_T=m v0'/eta+O(1), l_Tv=-m v0'/eta²+O(1). The potentially cubic singularities in both numerators cancel exactly (symbolically checked). D=v0 m(m+2)/eta²+O(eta^-1) has nonzero leading term, so U,V extend analytically through the pole, smoothly in time. Their derivatives, and hence Ric/(y^T)^2, extend analytically as well. The Ricci identity is rational in v and must hold as a rational identity if it holds on any open velocity interval. If lambda(T)!=0 then lambda p has a pole while Ric/(y^T)^2 does not: contradiction. At v=0 p is regular by the axis hypothesis. Consequently p has no finite poles at all and is a polynomial in v.

If its degree d>=2, p~c(T)v^d at infinity, D~d(d-1)/v. The logarithmic formulas give U,V=O(1), their v derivatives O(v^-2), and their time derivatives bounded on intervals of stable degree. The direct Ricci contraction in rotational form (see NEAR-QUADRATIC-COSMOLOGY) is then O(1) as v tends to infinity. But lambda p grows as v^d for nonzero lambda. Hence p has degree at most one. Axis normalization and nondegeneracy force p=-1+A²v, i.e. quadratic FLRW; its Einstein equation forces H'=0, hence constant lambda.
In particular no rational profile of this class can realize a genuinely varying lambda: restrict to a time subinterval with lambda nonzero and lambda' nonzero and stable rational structure. No claim for unrestricted nonrational algebraic profiles, or for pathological changes in pole structure. This argument uses analytic continuation of a rational identity, not assumptions of physical regularity outside the timelike cone.

## 3. Temporal Randers ansatz

The general axis-normalized isotropic temporal Randers energy can be written E=1-c+c sqrt(1+d r²), c d>0, with c,d smooth, nonzero. (The corresponding f as a function of velocity is an affine combination of a constant and a square root of an affine quadratic; the sign of c selects branch.) Let x=sqrt(1+d r²), h=d'/2d. Then f=1-c+c/x, U=cd/x³, V=cd/x and x_T=h(x²-1)/x. The logarithmic curvature identity reduces the Einstein condition to a rational polynomial identity in x. Symbolic elimination, treating derivatives of c,h as jets, gives the following:
- For c=1 on an interval, the metric is quadratic. Its residual lambda(x)-lambda(1)=-2h'(x²-1), hence h'=0.
- If c!=1, the numerator evaluated at the formal root x=c/(c-1) of f is proportional to -(2c²h+c c'-3ch+h)^2, with a nonzero factor. Thus c'= -h(c-1)(2c-1)/c. Differentiate this identity and substitute c'', c' in the residual polynomial.
- The coefficients of x² and x³ then imply h²(c-1)(2c-1)²=0 (when c!=0; the exceptional value c=5/9 in one elimination denominator gives h=0 directly). Thus on an expanding/nonstatic subinterval with h!=0 and c!=1 we must have c=1/2. For constant c=1/2 the residual is h'(x-1)/(x+1), forcing h'=0. If h=0, the relation forces c'=0, giving a static profile. Consequently on variable-lambda intervals no such temporal Randers energy is possible. This includes the critical unit temporal one-form. This is a local flat-spatial FLRW statement, not a claim about anisotropic Randers or other spatial geometries. The rational algebra can be checked with the audit.
A related fixed-shape search tested p=-1+q+c[(1+d q)^nu-1-nu d q] for nu in {1/2,1/3,2/3,1/4,3/4,-1/2,3/2} in the accelerating 0<k<1 family. Matching the earlier forced coefficients through q^4 and imposing the exact rationalized equation at sqrt[n](1+d q)=2 gives coprime polynomial constraints in k for every tested exponent. No candidate survives; this is only a finite ansatz test.

## 4. Status

Actually executed SymPy checks of the first two coefficient operators, logarithmic spray formulas, moving-pole cancellations, temporal Randers residual and elimination, and the finite radical tests. Audit records the core calculations. No elementary nonconstant-lambda profile found. No claim of a general non-elementarity theorem. The exact quadrature construction relies on the earlier analytic existence result and does not extend the light cone. No numerical Lambda-CDM integration, Lean verification or PW imposed. Next: investigate more general algebraic profiles or transformations enabling summation of the exact triangular series.
