# What can be summed in the normalized spherical example?

12 December 2026. Write f=1+sum w^j b_j(s) with f(0,s)=1. Use the [axial equations](FINSler-RICCI-SCHUR-FULL-SLIT-QUADRATURES.md) in dimension three. The following obstructions concern a particular normalization and specified sources. They do not prove that an elementary regular counterexample cannot exist.

## The source Lambda(u)=u

**Claim.** Even b1 is not Liouvillian over C(s). In particular no expression for f whose first axial coefficient is obtained by regular elementary specialization and differentiation can work in this gauge. Iterated convergent recursions are outside this finite-expression exclusion.

Put K(r)=r sqrt(1+r² b1(r²)). The axial equation is

    K''=-(r²/2)K,     K(0)=0,     K'(0)=1.

If b1 were Liouvillian so would be K over C(r), by algebraic substitution (the derivation acquires the factor 2r) and adjoining a square root. Here Liouvillian means obtainable in a finite tower of algebraic extensions, primitives and exponentials of primitives, in the usual complex differential field setting.

We use only the necessary direction of the Kovacic criterion, as stated for y''=nu y in [Theorem 1, p. 19 of arXiv:1710.07823](https://arxiv.org/pdf/1710.07823#page=19). The field is C(r), its constants are algebraically closed, the equation is homogeneous of order two in reduced form and nu=-r²/2 is nonconstant rational. A nonzero Liouvillian solution implies some solution has algebraic logarithmic derivative. It need not be the solution with the initial conditions above.

Every local solution of this equation extends to an entire function. For example the two series at zero have a_2=a_3=0 and a_{m+4}=-a_m/(2(m+4)(m+3)), with arbitrary a_0,a_1, hence infinite radius and Wronskian one for the standard pair. Thus any proposed algebraic logarithmic derivative is single-valued meromorphic on C and rational. Indeed the polynomial equation bounds its growth by a power at infinity by the polynomial root bound, with possible finite poles only at zeros of the leading coefficient. Every finite pole has residue one since a nontrivial solution has only simple zeros.

Write this rational function as omega. At infinity omega'+omega²=-r²/2 forces omega=ar+b+N/r+O(r^-2), where N is the number of finite poles and a²=-1/2. Comparing the linear and constant terms gives b=0 and a(1+2N)=0, impossible.

This explains why the original Einstein coefficient, despite its simplicity, is a poor choice for finite elementary summation. This result is independent of the elementary existence proof. It makes no claim about singular limits of parameter-dependent special functions, general coordinate changes or other sources.

## A rational source with two rational angular coefficients

Instead choose K(r)=r/sqrt(1+r²). Then Lambda(u)=-2K''(sqrt(u))/K(sqrt(u))=6/(1+u)², extended at zero. Write M=1/(1+s). The unique normalized analytic solution exists by the previous proof (or clear (1+w+s)² in the elementary argument, use Z_m≤6+tQ(t,Z_{m-1}) and bound Z_m by 7). The first coefficients are

    b1=-M,     b2=M²+M³/8.

For verification, let g=1+w b1+w² b2. Direct substitution into the exact trace gives

    Lambda(w+s) g - R(g) = w² F3(s)+O(w³),
    F3=3(360s³+823s²+560s+86)/(4(1+s)^5).

This determines the second coefficient uniquely by the triangular axial equations. The [script](scripts/schur_axial_summation.py) uses rational functions in s and retains exactly the required w coefficients. Differentiation in w of the spray coefficients is accompanied by a factor w.

Could all terms be rational? The third equation for the leading change beta of B is

    2s beta' + (3-6s M'/M) beta = F3/6,
    beta = -3(b3+s b3'-5s M'/M b3)/M.

Set s=r². Then the derivative of r³ beta(r²)/M(r²)³ equals

    r² F3(r²)/(6 M(r²)³)
    =45r^4+103r²/8-3/4-5/(8(1+r²))+11/(8(1+r²)^2).

Its residue at i is -i/32. A primitive consequently gains a nonzero additive constant on each circuit about i. This infinite monodromy excludes an algebraic primitive. Therefore beta, and hence b3, cannot be algebraic. In particular f cannot be jointly algebraic in w,s. Indeed its w derivatives would be algebraic by differentiation in characteristic zero and evaluation at w=0 preserves algebraicity for analytic germs after removing the common power of w in a polynomial relation. This does not exclude elementary transcendental functions such as arctangent.

The earlier example b1=1 developed arctangents already in b2. This source postpones the first transcendental obstruction by one coefficient. A preliminary expansion through ordinary degree 14 suggested the pattern but was superseded by the exact rational identity above.
