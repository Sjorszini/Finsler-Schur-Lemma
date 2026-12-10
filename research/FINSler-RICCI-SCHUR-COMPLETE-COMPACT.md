# Geodesically complete and compact critical Randers counterexamples

10 December 2026. A simple global strengthening of the author's three-dimensional conic Randers note and the unified Poisson construction. No new ansatz or nonlinear existence machinery is required. Completeness here is affine geodesic completeness on the regular conic domain, in both parameter directions, not a claim about a separating distance or a Hopf–Rinow theorem for conic metrics.

## 1. The original manuscript's example is geodesically complete

Let (N,gamma) be a complete Riemannian manifold and take M=R_t x N, or S^1_t x N with its globally defined angular one-form dt. For any globally smooth u on N, define

    r=sqrt(a²+gamma(w,w)), a=dt(y), w=y_N,
    F=e^(2u)(r+a)

on the slit bundle with the negative t-ray omitted. Its fundamental tensor is positive definite on this domain, as in the original note. No Einstein assumption is needed for the following completeness assertion.

Along any affinely parametrized canonical geodesic, the autonomous regular 2-homogeneous Lagrangian L=F² has constant energy L. Write F=c>0 along the geodesic. Cyclicity of t gives conservation of

    p_t=partial_a L=2F²/r.

Since p_t>0, r=2c²/p_t is a positive constant. The speed with respect to the complete product metric dt²+gamma is therefore constant. On any finite affine parameter interval the base curve remains in a closed bounded ball of that complete Riemannian product, hence a compact subset by Hopf–Rinow. Over that subset the velocities of fixed product norm r lie in a compact sphere bundle. Furthermore

    r+a=c exp(-2u)

is bounded strictly away from zero there, so the lifted trajectory stays in a compact subset of the regular conic domain. The smooth geodesic vector field can therefore be continued across any finite endpoint of its maximal interval, in either direction.

In particular the author's metric F=e^(2v)(|y|+y^t) on all of R³ is geodesically complete, with lambda=2 exp(-4v) and nowhere-vanishing d lambda=-8 exp(-4v) dv. This strengthens the original manuscript without changing its curvature proof. The result also applies to every globally smooth harmonic transverse conformal factor on Euclidean space in the preceding three-dimensional classification.

## 2. Completeness of the entire positive-definite Poisson family

Let (N,gamma) be complete Riemannian, phi>0 any globally smooth function, and put M=R_t x N (or S^1_t x N). Use the established Poisson metric

    F=(sqrt(a²+phi gamma(w,w))+a)/phi,
    r=sqrt(a²+phi gamma(w,w)).

Along any canonical geodesic F=c>0 and p_t=2c²/r are conserved, so r>0 is constant. The defining quadratic equation for F gives the identities

    a=phi c-r,
    gamma(w,w)=2rc-phi c².

Positivity of phi and gamma implies

    0<phi c<=2r,   |a|<=r,   gamma(w,w)<=2rc.

The product speed is thus uniformly bounded, even when phi or its derivatives are unbounded on the base. Completeness of the product metric confines the base to a compact subset on any finite parameter interval. On this compact subset phi has a positive minimum and the velocities are bounded. The constants r>0 and r+a=phi c>0 keep the entire trajectory in a compact subset of the regular cone. The same ODE continuation argument proves geodesic completeness.

If gamma is Ricci-flat, the established exact Ricci identity gives Ric_F=(Delta_gamma phi/2)F². This provides an entire globally defined class of complete conic Einstein metrics with nonconstant coefficients.

Example on R^n: flat gamma and phi=e^(2v) give lambda=2e^(2v), d lambda=4e^(2v) dv, complete with precisely one excluded ray. This works in all n>=3. The lower bound on phi along a finite segment comes from compactness, not a global positive lower bound on phi.

## 3. Compact geodesically complete counterexample in every dimension n>=3

Use the flat torus T^n=(R/2pi Z)^n with angular coordinates t,v,z_1,...,z_(n-2) and the globally defined angular one-forms. Set phi(v)=2+cos v, gamma=dv²+sum dz_i². The explicit metric

    F = [sqrt((y^t)²+(2+cos v)((y^v)²+sum (y^z_i)²))+y^t]/(2+cos v)

is positive definite on all nonzero directions except the negative t-ray, with smooth degeneration of L on that ray. The Poisson identity of the earlier note gives exactly

    Ric_F = -(cos v)/2 F².

Since lambda=-cos(v)/2 is nonconstant, this is a compact conic counterexample to Ricci–Schur, geodesically complete by section 2. The domain, metric, and coefficient descend from the Euclidean covering space because all data are periodic. The zeroes of d lambda are unavoidable for a smooth real-valued function on a compact boundaryless manifold; thus this example does not have nowhere-vanishing differential.

More generally, on any compact connected Ricci-flat Riemannian N without boundary, every smooth lambda with zero integral over N is realized by solving Delta_gamma phi=2 lambda and adding a sufficiently large positive constant to phi. The zero-mean condition is also necessary in this untwisted compact product class by integration of the Laplacian. This uses the standard Poisson solvability theorem on compact Riemannian manifolds (kernel constants). It is not a classification of all compact conic Einstein metrics. In particular this class cannot yield a strictly positive lambda on a closed base.

## 4. Suggested manuscript addition

For the existing theorem with I=R and u(v)=v, add after the curvature proof: "The example is also geodesically complete. Indeed, along an affinely parametrized geodesic both F_u and the cyclic momentum partial_(y^t)(F_u²)=2F_u²/|y| are conserved. Thus |y| is constant. No geodesic can escape to infinity in finite parameter or approach the excluded ray at a finite base point, since F_u remains positive. The geodesic equations therefore extend for all real affine parameters."

If including the unified Poisson construction, a single additional sentence supplies the compact example: "On the flat torus, taking phi=2+cos v gives the nonconstant coefficient lambda=-cos(v)/2; the resulting metric is again regular off one ray and geodesically complete." The completeness argument for the Poisson family is the two conserved quantities above.

## Status

The new results follow by the exact conserved quantities and standard continuation of smooth ODEs on compact subsets; no new numerical or symbolic execution is needed or claimed. The Poisson curvature formula is taken from the previously derived exact identity, with the torus specialization obtained by elementary differentiation. All results remain conic, not full-slit regular, and no assertion about metric-space completeness is made. The existing original PDF has not been modified or uploaded in this follow-up. No literature priority claim or independent external proof review.
