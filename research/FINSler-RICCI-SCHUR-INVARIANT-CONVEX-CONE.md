# Complete positive Einstein–Randers counterexample on a convex cone with separating finite distance

10 December 2026. A simple strengthening of FINSler-RICCI-SCHUR-POSITIVE-COMPLETE.md. Keep the same explicit metric but restrict its domain by a conserved quantity. The resulting conic metric has convex fibers, complete affine geodesics, a finite point-separating asymmetric length distance, positive uniform Ricci lower bound, and nonconstant Einstein coefficient on a noncompact manifold.

## Construction and convexity

On R³ put omega=dt+v dx, phi=2+cos(v)/2, a=omega(y), Q=(y^v)^2+(y^x)^2, r=sqrt(a²+phi Q), F=(r+a)/phi. On its original domain r+a>0 the established twisted Poisson formula gives Ric=(1/2-cos(v)/4) F². Restrict to A={r+a>0, r/F<7/5}. This is an open fiberwise nonempty convex cone: writing k=7/5, d(v)=phi/k-1, the inequality is equivalent to a/r>d(v), where 1/14<=d<=11/14, or

    a > d sqrt(phi/(1-d²)) sqrt(Q).

The right side is a positive multiple of a Euclidean norm of the transverse component. The Hessian stays positive definite. The metric is a restriction of the critical Randers metric, not regular on the full slit bundle, and no longer claims only one omitted ray on this restricted domain.

## Geodesic completeness and distance

F and p_t=2F²/r are conserved along canonical geodesics on the original domain. Thus r/F is conserved. Every geodesic starting on A stays in A for its entire real affine parameter interval, by the already established original-domain completeness. Consequently the restricted structure is also geodesically complete in both directions. The original quotient transformations preserve r,F and A, so the restriction also descends to the compact Heisenberg quotient.

For the complete auxiliary Riemannian metric h0=omega²+dv²+dx², we have on A
    F > (5/7)r >= (5/7) sqrt(h0(y,y)).
Thus the infimum D(p,q) of F-length over admissible piecewise smooth curves is at least (5/7) d_h0(p,q), and separates distinct points (provided finite reachability, proved next). Also F <= (4/3)sqrt(5/2) sqrt(h0(y,y)), though this does not give a distance upper bound by d_h0 because admissible directions are restricted.

Every ordered pair is reachable on the cover. For any regular piecewise smooth transverse planar path (v(s),x(s)), lift it by choosing a=3 sqrt(Q), i.e. t'=3 sqrt(Q)-v x'. This is admissible since a/r=3/sqrt(9+phi)>11/14. For a positively oriented circular loop of radius R based at the initial transverse point, the t increment is 6 pi R-pi R². A sufficiently large circle makes this as negative as desired. Follow it by a straight planar segment to the target transverse point (omit if zero). A final positive vertical segment adjusts t to exactly the required endpoint, since a>0, Q=0 is admissible. All nontrivial segments have nonzero admissible velocity; piecewise smooth admissible curves suffice for the length infimum. This proves D<infinity for every ordered pair. Triangle inequality follows by concatenation; D(p,p)=0 by the constant curve (or zero-length convention). The same properties descend to the quotient by projecting paths and using its descended Riemannian lower bound.

In particular, on R³, D(p,q)>= (5/7) times the Euclidean separation of their transverse positions, so its diameter is infinite even with Ric>=F²/4 and affine geodesic completeness. Do not interpret this as a contradiction to regular Finsler Bonnet–Myers: the admissible tangent directions are restricted and minimizing-geodesic existence is not implied by affine completeness here.

Caution about topology: the length distance is finite and separating but need not induce the original manifold topology. In fact for p=(t0,v0,x0) and q=(t0-epsilon,v0,x0), epsilon>0, any admissible curve has a>sqrt(Q)/14. With L_perp=int sqrt(Q), the t increment equals int a-int v dx and the transverse path is closed, so int v dx=int(v-v0)dx <= L_perp². Negative t increment forces L_perp>1/14 (the purely vertical case is impossible). Hence D(p,q)>=5/98 for every epsilon>0. Thus D(p,q) does not tend to zero as q approaches p along the negative vertical direction. This is a genuine finite asymmetric distance in the separation/triangle sense, not a claim of topology compatibility or metric-space Hopf–Rinow. The earlier full admissible domain instead has zero infimal length for such endpoints.

## Short independent curvature check for this particular example

In coordinates (t,v,x), write b=y^v, c=y^x. The canonical half-spray from the stationary lift is
    G=(bc/2-F b(phi'+v)/2, -F c/2+F² phi'/4, F b/2).
Treat F as an independent variable when forming A=G_y|_F and B=G_F. From the implicit quadratic equation phi F²-2(y^t+v c)F-b²-c²=0,
    m=F_y=(F,b,Fv+c)/r,
    F_x=(0,(2cF-phi'F²)/(2r),0).
Direct algebra gives mB=0, tr A=0, tr A²=-F²/2, F_x=m A. Hence div_y G=0 and the extra derivative terms cancel:
    Ric=F² phi''/2+2 F_x B-tr((A+Bm)²)
       =F²(phi''+1)/2.
This verifies the exact curvature identity without computing a full Riemann tensor. The displayed algebra and rational cone bounds were actually executed in a local SymPy/Fraction check during this turn; script retained.

## Context and scope

The distinction between conic Finslerian separation and an ordinary Finsler distance is discussed in Javaloyes–Sanchez, On the definition and examples of Finsler metrics (2014), https://journals.sns.it/index.php/annaliscienze/article/view/356. The search result for the article explicitly mentions non-pointwise-convex conic examples with vanishing separation; no full-text literature priority audit was performed. All assertions above follow from explicit algebra, the previously established spray and first integrals, and elementary path constructions. This is an optional follow-up to the original short manuscript; its elementary one-ray counterexample should remain the main result. No full-slit regularity, independent human review, or PDF upload is claimed.
