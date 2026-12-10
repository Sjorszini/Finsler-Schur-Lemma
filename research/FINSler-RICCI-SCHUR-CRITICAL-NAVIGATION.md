# Critical Randers navigation and the rescaled geometry

10 December 2026. Follow-up to the explicit four-dimensional Ricci–Schur counterexample. The author asks for navigation data and for the properties of the rescaled Randers background and one-form. This note uses direct tensor algebra; no new Einstein or PW solution is claimed.

## 1. Randers data and exact navigation relation

Let h=dt²-dv²-gamma, where gamma is the unit round sphere metric. Put a=e^(4v) h, b=e^(2v) dt, and F=sqrt(a(y,y))+b(y) on the forward h-timelike cone. Write X=a^{-1}b=e^(-2v) partial_t and H=b⊗b-a=e^(4v)(dv²+gamma). Then a(X,X)=b(X)=1, H is positive semidefinite of rank three with kernel span(X), and H(y,y)=e^(4v)(dv(y)²+gamma(y_S,y_S)).

Set B=b(y), S=H(y,y). The exact parabolic navigation relation is

 F²-2 B F+S=0, F=B+sqrt(B²-S), B>0, B²>S.

The unit indicatrix satisfies 2 b(y)=1+H(y,y), with H(y,y)<1 for the chosen forward timelike branch. It is an open portion of a paraboloid, not a translated central quadric.

The ordinary inverse Zermelo construction for Randers data (a,b) is g_nav=(1-b²)(a-b⊗b), W=-a^{-1}b/(1-b²), where b²=a^{-1}(b,b). Here b²=1 identically, so these formulas do not define nondegenerate navigation data. More intrinsically, suppose a nondegenerate metric g and wind W satisfy g(y-F W,y-F W)=F² throughout an open cone. Put c=g(W,W)-1. Substituting F²=2BF-S gives 2(cB-g(y,W))F+g(y,y)-cS=0. Since sqrt(a(y,y)) is not a rational function of y (a is a nondegenerate rank-four quadratic form), the coefficients of this radical must vanish identically, giving g(y,W)=cB and g(y,y)=cS. The latter is degenerate, a contradiction. This excludes ordinary navigation with a nondegenerate pseudo-Riemannian sea, not more general wind structures or a higher-dimensional lift. The critical Randers case is distinct from the critical-wind Kropina case.

For a regularized b_c=c b, 0<c<1, the usual inverse formulas give g_nav,c=(1-c²)(a-c² b⊗b) and W_c=-c X/(1-c²). This is only an algebraic regularization; no Einstein claim for c<1. Its singular limit gives the above paraboloid.

## 2. Rescaled background and one-form

Write sigma=2v and a=e^(2sigma)h, b=e^sigma dt. The standard conformal connection difference and h-parallel dt give, in the convention (nabla_i b)_j,

 nabla^a_i b_j=e^sigma [h_ij (dt)^k sigma_k-(dt)_i sigma_j]
              =-b_i (d sigma)_j.

Thus b has constant squared norm +1, is not parallel or Killing, and db=d sigma wedge b. The symmetric derivative is -b_(i sigma_j). Its dual X is hypersurface orthogonal (b wedge db=0), divergence-free, shear-free and expansion-free: the projection of nabla b to X-perpendicular in both indices is zero. Its acceleration covector is nabla_X b=-d sigma, so X is not geodesic. The original K=partial_t=e^sigma X remains Killing for a, with squared length e^(2sigma); K is not of constant length. Its dual a(K,.)=e^(2sigma)dt is a Killing one-form, distinct from b.

In the coordinate r=e^(2v)/2>0 the data simplify to

 a=4r² dt²-dr²-4r² gamma, b=2r dt,
 X=(2r)^(-1) partial_t, H=dr²+4r² gamma.

The rescaled background is a pseudo-Riemannian cone (with spacelike radial direction); r partial_r is homothetic, with Lie derivative 2a. The unit Killing normalization X has acceleration vector (1/r) partial_r. The degenerate spatial navigation tensor H is the pullback of a Riemannian cone metric on the t-quotient; K preserves both H and b.

By the conformal Ricci formula in dimension four (standard Ricci sign of the original spray calculation), Ric_a=Ric_h+2(d sigma⊗d sigma-|d sigma|_h² h)=8 dt²-7 gamma. Thus a is not Einstein; its scalar curvature is 22 e^(-4v). The Finsler Einstein coefficient for L=-F² is lambda=e^(-4v)=1/(4r²). This is an Einstein Randers Lagrangian with a non-Einstein alpha metric and a unit, non-Killing beta.

## 3. Status

The identities above are algebraic or direct conformal tensor computations, not a Lean formalization. No independent full spray or PW calculation was executed for this note. The original counterexample and its domain restrictions are unchanged. Standard navigation inverse formulas and the parabolic singular Randers terminology can be compared with Bao–Robles–Shen, Zermelo navigation on Riemannian manifolds (2004), and Tang–Yu, Some remarks on Einstein–Randers metrics (2018). No novelty claim for the navigation degeneracy.
