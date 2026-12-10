# Complete critical Randers counterexamples with uniformly positive Einstein coefficient

10 December 2026. A short global consequence of the exact twisted Poisson identity and the earlier completeness proof. This strengthens the compact torus example (whose coefficient changes sign). It is conic, not a regular full-slit construction.

## 1. Explicit metric

On R^3 with coordinates (t,v,x), set omega=dt+v dx, gamma=dv²+dx², phi=2+(1/2) cos v. Write a=omega(y), Q=gamma(y,y), r=sqrt(a²+phi Q), and

    F=(r+a)/phi.

The domain is every nonzero vector except the negative partial_t ray. The fundamental tensor is positive definite on that domain, by the Hessian argument of the preceding Poisson and Brinkmann notes. The squared Randers norm of beta=omega/phi is 1.

The exact twisted Ricci formula in FINSler-RICCI-SCHUR-BRINKMANN-LIFT.md applies locally and globally: gamma is flat, Omega=d omega=dv wedge dx is parallel, Omega_ij Omega^ij=2, and Delta phi=-(1/2) cos v. Therefore

    Ric_F = [1/2-(1/4)cos v] F²,

with 1/4 <= lambda <= 3/4. The coefficient is nonconstant. Its differential is not everywhere nonzero (and cannot be on a compact boundaryless base). The construction extends to every n>=3 by adding flat transverse coordinates to gamma, with the same coefficient.

## 2. Affine geodesic completeness

Both F=c>0 and the cyclic momentum p_t=partial_(y^t) F²=2c²/r are conserved along each canonical geodesic, since omega and phi are t-independent. Hence r is constant. The defining equation of F gives

    a=phi c-r,    Q=2rc-phi c².

As Q>=0 and phi>0, |a|<=r and Q<=2rc. The Riemannian auxiliary metric h0=omega²+gamma has uniformly bounded speed along each such geodesic. It is complete on R³: in finite h0-length, v and x remain bounded because their speeds are bounded by h0-speed, and |t'|<=|a|+|v||x'| then controls t on any finite segment. Equivalently, for a geodesic the displayed constants directly bound v',x', then t' on finite affine intervals. Thus the base stays in a compact set over every finite time interval, and the coordinate velocities are bounded there. Since r>0 and r+a=phi c>=3c/2, the state stays in a compact subset of the regular conic domain, where smooth ODE continuation applies in both directions. The added flat coordinates satisfy the same speed estimate.

This gives a noncompact, affinely geodesically complete conic Einstein manifold with a uniform positive Ricci lower bound.

## 3. Compact quotient

The transformations
    T(t,v,x)=(t+2 pi,v,x),
    V(t,v,x)=(t-2 pi x,v+2 pi,x),
    X(t,v,x)=(t,v,x+1)
preserve omega, gamma, and phi (check V^*omega=d(t-2 pi x)+(v+2 pi)dx=omega). Their group consists of maps
    (t,v,x) -> (t+2 pi k-2 pi m x, v+2 pi m, x+l)
for integer k,m,l. This formula shows a free and properly discontinuous action: on compact sets v and x bound m,l, and then t bounds k. A fundamental box is 0<=t<2 pi, 0<=v<2 pi, 0<=x<1, with boundary identifications; its closure is compact and meets every orbit. The quotient is a compact smooth Heisenberg nilmanifold, with a circle bundle over the flat two-torus. Because the transformations preserve all metric data and the excluded ray, F descends. Geodesic completeness descends by lifting geodesics to the complete covering metric.

Thus one obtains an explicit compact complete critical Randers counterexample whose Einstein coefficient is uniformly positive and nonconstant, with precisely one excluded ray per tangent space. In higher dimensions take the same quotient times a flat torus with the above transverse extension (not a naive product of Finsler norms). The universal cover is noncompact and complete.

## 4. Why this is not a contradiction to Bonnet–Myers

The ordinary Finsler Bonnet–Myers theorem assumes a regular full-slit Finsler structure, with its corresponding global minimizing-geodesic theory. The present conic structure lacks that hypothesis. In fact its length infimum between distinct points need not separate points, even when restricting to admissible smooth curves.

For a concrete proof on the cover, fix p=(t0,v0,x0) and q=(t0-T,v0,x0), T>0. For s in [0,1] choose
    t(s)=t0-T s,
    v(s)=v0+delta (cos(2 pi s)-1),
    x(s)=x0+delta sin(2 pi s).
Then Q=(2 pi delta)^2>0 everywhere, so these curves are admissible, including at the endpoints. For small delta>0, a=-T+v x'<=-T/2, and rationalizing F gives
    F=Q/(r-a) <= Q/T.
Hence the F-length tends to zero as delta->0 although p!=q. No admissible nonconstant curve has zero length. This proves failure of separation and of existence of a minimizing curve for these endpoints. It also explains why the classical completeness-plus-positive-Ricci compactness argument cannot be applied, without asserting a general conic comparison theorem.

For the standard regular theorem see the Finsler geometry survey in MSRI volume 50, https://library.slmath.org/books/Book50/files/07Ra.pdf (web search result explicitly states the lower bound for all nonzero tangent vectors); only the search excerpt was inspected in this turn, not the full PDF or a priority audit.

## 5. Scope and manuscript advice

The strongest new result is the uniformly positive, complete example, with compact and noncompact realizations of one formula. It follows directly from the previously proved twisted Poisson identity, elementary differentiation, exact first integrals, and explicit quotient transformations. No new symbolic execution is needed or claimed. The untwisted original example is still the simplest for the main short note; the positive compact example could be a concluding remark or a separate global follow-up. No full-slit, independent-review, or literature-priority claim. No original PDF uploaded or modified in this turn.
