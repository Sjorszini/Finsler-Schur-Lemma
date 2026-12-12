# Closed one-form projective deformations: a nonspherical rigidity obstruction

12 December 2026. Final focused closed-form investigation before freezing the scalar-majorant full-slit construction for independent review. This is a restricted rigidity result, not a new counterexample or a claim that no elementary counterexample exists.

## Statement

Let F0 be a reversible smooth positive-definite full-slit Finsler metric on an n-dimensional manifold, n>=3, and let beta be a closed one-form such that F=F0+beta is also a regular positive-definite full-slit Finsler metric. Use Ric to denote the two-homogeneous spray trace, and put k=n-1.

If Ric0=K(x) F0² and Ric_F=lambda(x) F², then on each connected component of the open set beta != 0,

    K=4 lambda,     d lambda=dK=0,     lambda<=0.

Neither Einstein coefficient is assumed constant beforehand. In particular a reversible Ricci-constant background cannot produce a nonconstant Einstein coefficient by a closed one-form deformation, with no symmetry, completeness or analyticity hypothesis. On the interior of beta=0 the deformation is identical to F0; the assertion on beta !=0 does not imply a general Schur theorem for F0.

There is also a distinct obstruction: if F0 is any reversible Berwald metric (not assumed Einstein), and F0+beta is Einstein, its coefficient must be constant on each connected base component.

## 1. Projective formula and even/odd identities

Since beta is locally exact, the length functional of F differs from that of F0 by an endpoint term. Thus their oriented unparametrized geodesics coincide. In Heefer's convention G=G0+2P y, so along a unit-speed F0-geodesic let

    b=beta(y),     c=db/dt,     d=dc/dt,
    R0=Ric0(x,y),     P=c/[2(1+b)].

Here y has F0(y)=1, and all time derivatives use the F0 affine parameter. The formula for P follows from conservation of F along its own spray and its degree-one homogeneity. The standard projective Ricci formula is

    Ric_F=R0+k(P²-dP/dt)
         =R0+k[3c²/(4(1+b)²)-d/(2(1+b))].

For a direct derivation of the projective formula, use the half-spray G0/2 and shift it by P y in the coordinate trace
    2 div_x (G/2) - y.partial_x div_y (G/2)
      +2(G/2).partial_y div_y (G/2) - tr(((G/2)_y)²).
Euler homogeneity of P and the quadratic spray yields k(P²-S0 P), where S0=y.partial_x-G0.partial_y. This is the displayed derivative along the F0-geodesic.

Reversibility makes R0 and c even and b and d odd under y -> -y. Full-slit positivity implies |b|<1 everywhere on the F0 unit indicatrix. If Ric_F=lambda F², applying the equation to both directions gives

    R0(1±b)²+k[3c²/4 ∓ d(1±b)/2]=lambda(1±b)^4.

Subtract and add these equations to obtain the exact identities

    d=(4/k)b[R0-2lambda(1+b²)],                         (1)
    R0=lambda(1+3b²)-3k c²/[4(1-b²)].                  (2)

They apply even when F0 is not Einstein.

## 2. Proof for an Einstein background

Now R0=K(x). Substitute (2) in (1), obtaining

    d=-4lambda b(1-b²)/k-3b c²/(1-b²).

Differentiate (2) along the background geodesic, and use b'=c, c'=d. Cancellation gives

    dK(y)=(1+3b²)d lambda(y)
                +4bc(4lambda-K)/(1-b²).                (3)

Fix a point where beta !=0. At b=0 this says d(K-lambda) vanishes on the kernel of beta, because every nonzero vector in that hyperplane can be rescaled to F0=1. Hence d(K-lambda)=eta beta for a scalar eta at the point.

Suppose 4lambda-K !=0 at the point. For every b !=0, (3) and (2) imply respectively

    eta-3b d lambda(y)=4c(4lambda-K)/(1-b²),
    c²=4(1-b²)[lambda(1+3b²)-K]/(3k).                 (4)

Fix b strictly between zero and the maximum of beta on the F0 unit indicatrix. The level set beta(y)=b on that indicatrix is the boundary of the hyperplane section of the strictly convex unit ball, a connected (n-2)-sphere spanning the section hyperplane. This uses n>=3. The second equation of (4) makes c² constant on this level; continuity makes c itself constant. The first equation therefore makes the linear function d lambda(y) constant there. Its restriction to ker beta must vanish. Thus d lambda=mu beta for some scalar mu at the point.

Put t=b² in (4), square the first equation and use the second. After cancellation of positive 1-t,

    (eta-3mu t)²(1-t)
      =64(4lambda-K)²[lambda(1+3t)-K]/(3k).            (5)

This is a polynomial identity on a nonempty interval of t. The cubic coefficient gives mu=0. Adding the constant and linear coefficient comparisons then gives 64(4lambda-K)³/(3k)=0, a contradiction. So 4lambda=K at every point of the open set beta !=0.

Consequently dK=4d lambda on this open set, and (3) reduces to
3(1-b²)d lambda(y)=0. Thus d lambda=0 there, and (2) gives

    c²=-(4lambda/k)(1-b²)²,

so lambda<=0. This proves the statement. In particular no nontrivial deformation of a positive Einstein background of this type is possible. If K is constant on a connected base, lambda equals K on the interior of beta=0 and K/4 on beta !=0; continuity extends these alternatives to the boundary and connectedness forces lambda constant.

## 3. Proof for a Berwald background without an Einstein assumption

Return to (1). For arbitrary nonzero y, homogeneity gives

    d_raw=(4/k) beta(y)[Ric0(x,y)-2lambda(F0²(x,y)+beta(y)²)],

where d_raw is the second derivative of beta(y) along an arbitrary-speed F0-affine geodesic. For a Berwald spray, the connection coefficients are independent of velocity. Ric0 is quadratic in y, the first derivative of beta along the geodesic is quadratic, and d_raw is cubic, by successive covariant differentiation. Equation (1) shows d_raw vanishes on the hyperplane beta(y)=0, so, at a point where beta !=0, that cubic polynomial is divisible by the linear polynomial beta(y).

On the open set beta !=0 and lambda !=0 we can therefore solve for the squared norm:

    F0²=Ric0/(2lambda)-beta²-k d_raw/(8lambda beta).

It is a quadratic polynomial in y, by the preceding divisibility and continuity at beta=0. Thus F0 is Riemannian on this open set, and F is an ordinary regular Randers metric there. The Bao–Robles Randers Schur lemma (n>=3) forces d lambda=0 on the set.

On the interior of beta=0, F=F0 is Berwald. Wherever lambda!=0 there, the Einstein equation makes F0² quadratic directly, so ordinary Riemannian Schur applies. On the interior of lambda=0, its differential is zero. These open sets together are dense; continuity of d lambda gives d lambda=0 everywhere. This proves the second claim.

## 4. Verification and limitations

Executed exact SymPy algebra for subtraction and addition of the two opposite-direction equations, substitution for d, and the differentiated identity (3). The polynomial argument in (5) and the Berwald divisibility argument are exact mathematical arguments, not numerical tests. The projective transformation formula is standard; see Z. Shen, On Projectively Related Einstein Metrics, https://arxiv.org/abs/math/9910100. For the regular Randers Schur theorem see Bao–Robles, Ricci and Flag Curvatures in Finsler Geometry (2004), Lemma 11, p. 242, https://library.slmath.org/books/Book50/files/06BR.pdf (checked in the earlier conic project). No exhaustive priority search, independent expert review or formal proof assistant check.

The result excludes the simplest exact projective deformations without spherical symmetry, including deformations of non-Riemannian reversible Ricci-flat backgrounds and non-Einstein reversible Berwald backgrounds. It does NOT exclude general non-Berwald non-Einstein backgrounds, arbitrary projective factors, nonclosed one-forms, conic metrics or other algebraic constructions. No finite closed-form full-slit counterexample was found. The existing scalar-majorant manuscript remains the preferred main result; the search is now paused in favor of review and paper preparation.
