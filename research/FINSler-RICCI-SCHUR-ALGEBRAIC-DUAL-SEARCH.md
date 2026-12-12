# Algebraic dual metrics: separable co-spheres, variable shapes, and anisotropic warps

12 December 2026. Follow-up to the general rational-pole obstruction at the author's request. Focused on algebraic dual norms, whose primal Legendre dual is generally nonrational. Three different mechanisms were tested. No new full-slit counterexample was obtained. The scalar-majorant construction remains the preferred positive result.

## 1. Separable square-root co-sphere (exact obstruction)

On an interval times an (n-1)-dimensional space form of sectional curvature K, n>=3, consider a reversible rotationally invariant regular co-sphere graph

    p_t = ± E(t,p),    E=sqrt(1-b(t) h(q)),    q=p²,
    p=|angular covector|.

Assume h(0)=0, h'(0)>0, and b>0; absorb the constant h'(0) into b, so h'(0)=1. This includes nonrational h (in particular, algebraic h), and allows a varying turning momentum. The two radial intercepts are normalized to ±1. The conclusion is local and only requires enough differentiability for the displayed Taylor coefficients and curvature.

Use the conserved angular momentum formulas of DUAL-RATIONAL:

    f=E-p E_p,    V=-E_p/p,    U=-E_pp,
    H_j=(log(f/j))_t/2 (j=U,V),
    lambda f² = (n-2) K q V²
             + (-H_U,t-H_U²+H_U f_t/f)
             + (n-2)(-H_V,t-H_V²+H_V f_t/f).

All t derivatives hold q fixed. The formula follows from the lengths of the projected rotation fields sqrt(f/U), sqrt(f/V) in the meridian and transverse screen directions; the transverse surface curvature term has multiplicity n-2. At q=0, f=1, U=V=b. Therefore

    lambda=(n-1)(b''/(2b)-3 b'^2/(4b²)).

For a short verification of the q coefficient, let
    A=1-b h,
    B=1-b(h-q h'),
    C=(h'+2q h'') A+b q h'^2,
where these primes are q derivatives. Then
    f=B/sqrt(A), V=b h'/sqrt(A), U=b C/A^(3/2),
    H_V=(B_t/B-b'/b)/2,
    H_U=H_V+(A_t/A-C_t/C)/2.
If h=q+g q²+O(q³), then B=1+O(q²), C=1+6g q+O(q²). Thus
    f²=1+bq+O(q²),
    V²=b²+O(q),
    H_V=-b'/(2b)+O(q²),
    H_U=-b'/(2b)-b'q/2+O(q²),
    f_t/f=b'q/2+O(q²).
Substituting gives the exact coefficient of q in the residual (right minus left):
    (n-2)(2 K b³-b b''+b'^2)/(2b).
It is independent of every higher Taylor coefficient of h. The Einstein equation forces b b''=b'^2+2 K b³. Hence
    lambda=(n-1)(K b-b'^2/(4b²)),   lambda'=0.
This excludes the whole separable square-root family, not just individual algebraic profiles.

## 2. A Hamiltonian finite-jet test for variable algebraic shapes

Use the energy Hamiltonian H=F*²/2. All quantities below are at (x,p), with y=H_p, J=H_pp and g=J^-1; H_x is a column covector. Strong convexity makes this Legendre change of coordinates valid on the real slit. In the full-spray convention the acceleration coefficient is

    G=J H_x-H_px y,
    N=G_p g/2,
    Ric=tr(G_x-G_p g H_px)-y dot (tr N)_x
                          +H_x dot (tr N)_p-tr(N²).              (1)

Here every x derivative on the right holds p fixed; the subtraction in the divergence converts it to the derivative holding y fixed. The middle two terms are the derivative along the Hamiltonian flow, with its sign reversed. The Einstein equation becomes Ric=2 lambda H, since L=2H under the Legendre map. Equation (1) is useful for dual algebraic candidates: no explicit inversion of the Legendre map is needed.

For H=sum_a A_a(x) h_a(p), G=sum_(a,i) (A_a)_{x^i} S_ai with
    S_ai=J e_i h_a-y^i (h_a)_p.
Set T_ai=(S_ai)_p g/2, d_ai=tr(T_ai). Then the residual Ric-2lambda H is linear in all second base derivatives of A_a and in lambda, quadratic in all first base derivatives. Its coefficient for the ordered second derivative (A_a)_{ij} is
    (S_aj)^i-y^i d_aj;
its coefficient for the ordered product (A_a)_i (A_b)_j is
    partial_(A_a)(S_bj)^i - ((S_bj)_p g (h_a)_p)^i
      -y^i partial_(A_a)d_bj + h_a partial_(p_i)d_bj
      -tr(T_ai T_bj).
Symmetrize when collecting independent Hessian entries and gradient products.

In dimension 3 with two scalar coefficient functions, treat the 12 second derivatives, 21 independent entries of the symmetric outer product of the 6 first derivatives, and lambda as 34 scalar unknowns. An exact linear system at finitely many covectors gives necessary conditions. It is legitimate to relax the outer product to arbitrary symmetric entries, but actual gradient products must have rank at most one. A matrix rank certificate obtained modulo a prime certifies a nonzero rational minor, not a floating-point threshold.

### 2a. Rational dual energy (algebraic primal norm)

Tested H=(A(x) r²+B(x) Q/r²)/2 with r²=sum p_i² and A>0. At A=1,B=1/10 the exact coefficient ranks modulo 1000000007 were:
    Q=p0^4:                         33
    Q=p0^4+2p1^4+3p2^4:             34
    Q=p0² p1²:                      34
For the axisymmetric rank-33 case, the one-dimensional modular kernel of a rank-33 submatrix has only two nonzero components in the ordered list of gradient products (lexicographically ordered pairs of six indices, after 12 Hessian entries): column 22=-1, column 25=1, zero-based. Its gradient block has rank four, and the principal minor in gradient indices 1,5 is -1. Thus this kernel cannot contain a nonzero outer product, not merely a generic arbitrary symmetric matrix.

### 2b. Genuine two-radical dual norm

Tested F*=A(x) sqrt(Q1)+B(x) sqrt(Q2), A,B>0, Q1=r², with
    Q2=2p0²+p1²+p2² (axisymmetric),
    Q2=2p0²+3p1²+5p2² (triaxial).
The energy is H=A² Q1/2+AB sqrt(Q1 Q2)+B² Q2/2. Apply the preceding formula with three linear coefficients c=(A²,AB,B²), then use the exact chain rule to express first/second derivatives of c in those of A,B. At A=1,B=1/3 the exact ranks modulo the same prime were respectively 33 and 34. The rank-33 kernel has exactly the same nonzero entries and rank-four gradient block as in 2a.

For the radical calculation, derivatives of chi=sqrt(Q1 Q2) are chi times rational functions. Their logarithmic derivative recurrence is
    R_empty=1, R_(I,i)=partial_i R_I + R_I partial_i(Q1 Q2)/(2 Q1 Q2).
Use both signs of chi at a rational sample p. The Einstein identity holds on the physical branch on an open set, so it holds as an identity in the quadratic extension of the field of rational functions in p, and also on the conjugate branch. Taking sums and differences of the two rows (dividing the difference by chi) gives rational coefficient rows. Thus modular evaluation at a prime and sample p for which Q1 Q2 is a nonzero quadratic residue certifies a rational minor; it does not depend on choosing a real square root or on numerical rounding. Samples with singular denominators modulo the prime are skipped.

### 2c. What these certificates prove, and what they do not prove

At a point normalize A=1 by a constant overall scaling of H, and write r=B/A. A constant scaling preserves the Einstein condition (rescaling lambda), and scales derivative jets invertibly. The finite rational coefficient rows then depend rationally on r, including the radical rows after the rational splitting described above. A nonzero rank-34 minor at the tested ratio remains nonzero except at finitely many r. For each rank-33 case select 33 independent rows and columns. The signed minors of the 33-by-34 matrix give a kernel vector rational in r wherever that rank-33 minor is nonzero. Its indicated gradient-block minor is not identically zero by the modular test, so it is nonzero except at finitely many r. Any actual solution vector of that submatrix must be zero there, since a nonzero multiple of this vector has a gradient-product block of rank at least two. This argument also covers an increase of the rank of the full sampled matrix to 34.

Consequently, for each of the five tested families, outside a finite exceptional set of shape ratios all first and second base derivatives of A,B vanish and lambda itself is zero at an Einstein point. In particular no Einstein metric in these families can have nonconstant B/A on a connected base: a nonconstant smooth ratio has a point with nonzero differential, and hence locally takes interval values; on that neighborhood one can choose a point outside the finite exceptional set, contradiction.

This is stronger than testing only planar or spherical dependence: A,B were unrestricted functions of all three base coordinates. It does NOT rule out a fixed exceptional ratio followed by a varying conformal scale. Neither does it classify other ellipsoid pairs or arbitrary sums of three or more radicals, moving ellipsoid axes, or general rational dual Hamiltonians. No claim is made that all algebraic metrics are impossible.

An independent conformal calculation for H=e^(-2sigma) h at sigma=0 gave full rank 13 (six Hessian entries, six gradient-product entries, lambda) for h=(r²+p0^4/(10r²))/2, h=(r²+(p0^4+2p1^4+3p2^4)/(10r²))/2, and h=(r²+p0²/5)(r²+p1²/7)/(2r²). Hence those particular fixed shapes also cannot yield variable Einstein coefficients by a conformal change. The general formula (1) was cross-checked against this conformal calculation at three exact sample jets.

## 3. An anisotropic homogeneous warp (exact finite-form obstruction)

This is different from the constant-shape conformal ansatz: allow two unequal transverse scale exponents. In coordinates (t,x1,x2) take

    H(t,p)=exp(-2 s t) h(p0,exp(-a t)p1,exp(-b t)p2),
    h=(r²+c p1² p2²/r²)/2,

where a,b,c,s are constants, s!=0, and require strong convexity on the full real slit. This is a rational dual norm with an algebraic primal Legendre dual. A translation in t combined with rescaling x1,x2 is a homothety, so a direction-independent Ricci ratio would be lambda(t)=C exp(-2s t), nonconstant if C!=0.

Rescale the coordinate t and an overall norm scale to set s=1 (or divide the homogeneous quadratic equations in the rates by s²). The unit radial direction at t=0 gives
    C=-a²-a-b²-b.
At the p1-axis strong convexity requires c+1>0 (the p2 Hessian entry is 1+c).

Using (1), at the two transverse axes the residual of Ric/(2H) minus C has numerators, up to a common nonzero factor:
    P=a² c+ab c+ab+3ac+a-b² c-b²+2c+1,
    Q=P with a,b exchanged.
At p=(1,1,0) and p=(1,0,1) it gives numerators R and R with a,b exchanged, where
    R=2a²c²-2a²c+3abc²+8abc+4ab+6ac²+2ac+4a
        -b²c²-4b²c-4b²+2bc²+4bc+4c²+4c+4.
All denominators are nonzero for a regular norm (in fact at these samples c>-1 suffices).

The axis difference factors:
    P-Q=(a-b)[(2c+1)(a+b)+3c+1].
For the second factor zero, the exact Groebner basis of P,Q,R,R_swapped and that factor is
    a+b-c+1,  b²-bc+b-c,  c²+c.
Since c>-1, this gives c=0, and (a,b)=(-1,0) or (0,-1), with C=0.

For a=b the two conditions simplify to
    P=(a+1)(ac+2c+1),
    R=2(a+1)(2ac²+ac+2c²+2c+2).
Either a=b=-1 (then C=0 and the change of radial coordinate gives a locally Minkowski norm), or c=-1/(a+2) and a²+6a+6=0. One root gives c=-(1+sqrt(3))/2<-1 and is not strongly convex. The other gives
    a=b=-3-sqrt(3), c=(sqrt(3)-1)/2.
It is a superficially promising candidate with nonzero C. However, at p=(0,1,1), the numerator of the residual is
    -4335-4981 sqrt(3)/2,
with denominator 8(c-4)(c+4)(3c-4) and an overall minus sign; it is nonzero. Thus this entire specific warp family yields no nonconstant Einstein coefficient.

The exact finite-point calculations were executed with symbolic rates and c; the anisotropic formula was cross-checked against (1) at three rational sample jets. Broader quartic choices were attempted but the symbolic scan did not finish, so no complete claim for all anisotropic warps is made.

## 4. A general quick filter for dual root metrics

For H a nonzero homogeneous energy with all logarithmic first derivatives in x and p rational in p, its higher derivatives are H times rational functions. Then from (1), J,g,y,G,N have the forms H times rational, H^-1 times rational, H times rational, H² times rational, H times rational, respectively. Every term of Ric is H² times a rational function. On lambda!=0, Ric=2lambda H therefore forces H itself to be rational in p. In particular a genuine dual m-th root energy H=P^(2/m)/2, with P a degree-m polynomial, cannot give a nonzero Einstein coefficient unless that power is rational. This is a dual analogue of the familiar root-metric rationality obstruction, and uses no symmetry or signature assumption beyond invertibility where the calculation is done. It does not exclude sums of independent radicals, which are generally not logarithmically rational.

## 5. Status and direction

The main practical result is an exact Hamiltonian formulation that avoids solving the Legendre map, and a finite-jet search method for algebraic dual candidates. The modular rank checks were actually executed, with deterministic rational samples; the nonzero minors are exact certificates, conditional on the displayed formula and chain rule. The separable result and the specific warp exclusion are analytic/algebraic proofs, not numerical nonexistence claims. No independent review or exhaustive literature-priority search was performed.

Reproduction files: [modular rank certificate](scripts/schur_dual_algebraic_rank.py) and [separable/anisotropic warp audit](scripts/schur_dual_warp_audit.py). Equivalent local computations were executed; the consolidated uploaded scripts have not been independently rerun from a fresh repository checkout.

A simpler positive example was not found. The remaining substantive possibility within this direction is a variable algebraic shape with enough independent parameters or a genuinely nonspherical curved homogeneous background, rather than a fixed pair of ellipsoids. The rank tests show why further arbitrary two-coefficient searches are unlikely to help. Keep the existing scalar-majorant proof unchanged. This work does not establish that a finite algebraic counterexample cannot exist.
