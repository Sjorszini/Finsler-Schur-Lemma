# Complete three-dimensional conformal classification for the critical Euclidean Randers norm

Follow-up to the author's conic Randers manuscript. A short exact nonlinear extension of Theorem 1: the conformal factor is allowed to depend on all three base coordinates. This is a classification of this particular critical conformal class, not of all critical Randers metrics and not a full-slit result.

## Theorem

On a connected product domain I_t x U_(v,x) in Euclidean R^3, write r=|y|, a=dt(y), P=r+a, and let F=e^(2u)P for any smooth u(t,v,x). Use the open conic domain P>0. Then F is Einstein if and only if either

1. u is independent of t and harmonic on the transverse plane. In that case lambda=2 exp(-4u)|grad u|².
2. exp(-2u)=At+B>0 for constants A,B. In that case lambda=-A²/2 is constant.

The constant conformal factors are included in both cases. In particular every example in this class with nonconstant Einstein coefficient is transverse harmonic. The conclusion is local on any open domain; product domains avoid possible global issues with disconnected fibers of the coordinate projection. Strong convexity and the single excluded negative t-ray are unchanged from the author's manuscript.

## Proof

Use the half-spray convention xddot+2G=0, so G here is half the manuscript's G. Let E=partial_t, W=grad u, b=du(y), c=u_t, h=|W|², ell=y^flat/r, and m=ell+dt. The background Hessian is g0=m tensor m+(P/r)(Id-ell tensor ell), as in the manuscript. The canonical conformal spray is

    D=G=(b+r c)y+r b E-r P W.

Indeed m(D)=P b, ell(D)=r² c, and direct substitution gives g0(D,.)=2bP m-P² du, the conformal spray equation. Its vertical derivative is

    N=(b+r c) Id+y tensor (du+c ell)
       +E tensor (b ell+r du)-W tensor ((2r+a)ell+r dt).

The trace in dimension n is J=(n-1)b+(n+1)r c. For the base curvature part, using H=Hess u and tr H=Delta u,

    2 div_x D-y dot partial_x J=(3-n)(H(y,y)+r H(E,y))-2rP Delta u.

For the vertical curvature part, the rank-one trace identity gives

    2 D dot partial_y J-tr(N²)
      =2P(P h-2c b)
        +(n-3)[(b+r c)^2-2 h rP].

Hence the general-dimensional flat-background formula is

    Ric = 2P(P |grad u|²-2u_t du(y)-r Delta u)
          +(n-3)[(du(y)+r u_t)^2-2|grad u|² rP
                   -Hess u(y,y)-r Hess u(E,y)].

In dimension 3 this simplifies to

    Ric = 2P[P |grad u|²-2u_t du(y)-r Delta u].

For Ric=lambda exp(4u)P² write K=lambda exp(4u)/2. Division by 2P yields

    (h-Delta u-K)r + (h-K)a-2c b=0.

The norm term and the linear form must vanish separately: the identity extends continuously to the excluded ray as an identity of this expression, and comparison of y and -y separates the even and odd parts. Thus

    K=h-Delta u,       (Delta u) E=2c W.

Equivalently Delta u=2c² and c grad_transverse u=0.

If c=0 everywhere, this says Delta_transverse u=0. If c is nonzero somewhere, on the open set c!=0 the transverse gradient of u vanishes and u_tt=2u_t². It follows there that dc=2c² dt. The same relation holds on the interior of the zero set (both sides zero) and at its boundary by continuity. Along any piecewise smooth path in the connected domain, c solves the scalar ODE c'=2t' c². Uniqueness implies that c never vanishes if it is nonzero at one point. Therefore u depends only on t, and (exp(-2u))''=0. For exp(-2u)=At+B we have K=-c² and lambda=-A²/2. Conversely substitution proves both cases.

## Manuscript recommendation

This result is a natural stronger main theorem if the note is to retain its original title and three-dimensional Euclidean conformal ansatz. The proof uses the same rank-one tensor calculation, with only one additional term r u_t y in the spray. The all-dimensional Poisson construction can remain a short independent remark. No need to include the twisted Brinkmann family if brevity is preferred.

Suggested abstract sentence: "We characterize all Einstein conformal deformations of the critical Randers norm |y|+y^t on Euclidean three-space: nonconstant Einstein coefficients occur only for conformal factors determined by harmonic functions on the transverse plane."

Actual verification in the current turn: exact symbolic rank-one trace identity in general n, and independent direct three-coordinate canonical spray and Ricci evaluations for a mixed quadratic u(t,v,x) and u=-log(t)/2 at a rational point (Ricci values 2705/36 and -25/8). All passed. The analytic classification above does not rely on these finite tests. No human or Lean review, no new literature priority assertion, no PDF upload.
