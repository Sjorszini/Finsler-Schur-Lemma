# Simple complete critical Randers counterexample with positive flag curvature

10 December 2026. The author prioritizes simplicity. No twist, quotient, extra dimension, or functional-analytic machinery is required for this conic result. In every dimension n>=3, on R_t x R^(n-1)_z choose

    phi=1+|z|²+exp(z^1),
    F=(sqrt((y^t)²+phi |w|²)+y^t)/phi, w=y_z.

This is the untwisted flat Poisson family. The Ricci formula immediately yields

    Ric_F=(n-1+exp(z^1)/2) F².

Its coefficient has nowhere-vanishing differential, and the metric is affinely geodesically complete by the already proved conserved-quantity argument. The regular domain omits precisely one ray in each tangent space, as before. In addition every flag curvature is at least 1, by the following stronger curvature formula.

## Exact flag curvature formula for the flat untwisted family

For any positive smooth phi(z) on Euclidean space, put a=y^t, r=sqrt(a²+phi |w|²), F=(r+a)/phi, W=grad phi, H=Hess phi, b=W·w, c=d phi, E=partial_t, m=F_y=(F dt+w·dz)/r. View W as a transverse vector on the product.

The canonical half-spray, in the convention xddot+2G=0, is G= -F b E/2 + F² W/4. The geodesic vector field S=y·partial_x-2G·partial_y conserves F and r, so

    S(w)=-F² W/2, S(W)=H w, S(m)=F_x=-F² c/(2r).

The vertical derivative N=G_y is

    N=-E tensor (b m+F c)/2+F W tensor m/2.

In particular m N=F_x. Use the spray curvature endomorphism R=2G_x-S(N)-N². Its transverse block follows directly from N_z=F W tensor m/2:

    (R V)_z=F² H V_z/2 - F (H w) m(V)/2.

Indeed the terms proportional to W cancel because S(m)=mN=F_x. Also mR=0, either by the standard angularity of canonical Finsler spray curvature or directly by differentiating mN and using the displayed formulas. The screen m(V)=0 maps isomorphically to the transverse vector space because F/r>0; on it the fundamental tensor is

    g_y(V,V)=F |V_z|²/r.

This follows by differentiating the implicit equation phi F²-2a F-|w|²=0 twice in the vertical directions. For any flag, choose the transverse flag vector V g_y-orthogonal to y, equivalently m(V)=0. Its curvature is exactly

    K(y,V) = g_y(V,RV)/(F² g_y(V,V))
           = Hess phi(V_z,V_z)/(2 |V_z|²).

This yields the Ricci trace (Delta phi)/2 again, and shows that convexity of the potential controls all flag curvatures, not merely their trace. The screen calculation applies in every dimension in positive signature; no indefinite flag inequality is claimed.

For phi=1+|z|²+exp(z^1),

    K(y,V)=1+(exp(z^1)/2) (V_z^1)²/|V_z|² >=1,
    lambda=n-1+exp(z^1)/2.

The coefficient is nonconstant and the flag curvature is not scalar in n>=3. This is not a counterexample to the scalar flag curvature version of Schur. Completeness: along any affine geodesic F=c0>0 and p_t=2c0²/r are constant; a=phi c0-r and |w|²=2r c0-phi c0² imply |a|<=r and |w|²<=2r c0. Thus the product speed is bounded and the curve stays in the regular domain on bounded time intervals. This proves completeness in both affine directions.

## Manuscript advice

The original elementary conformal example is still worth keeping. For the all-dimensions remark the untwisted Poisson example above gives, in one formula, completeness, everywhere nonzero d lambda, and uniformly positive flag curvature. It is not necessary to add the preceding twisted compact or invariant-cone constructions to the short note. The simpler option phi=exp(2v) remains sufficient if positive flag curvature in every flag is not desired.

## Verification and limitations

Actually executed in the local container: a symbolic screen-curvature calculation with arbitrary symmetric two-dimensional Hessian, gradient and velocities, verifying mR=0, the full transverse block formula, and the Ricci trace; also direct full-coordinate differentiation at an exact rational-coordinate point for phi=1+v²+z²+v³/4. Both passed. The general derivation above is algebraic, not inferred from finite tests. Script retained. This is still a conic metric, not regular on the missing ray, and the unrestricted length infimum may fail to separate points; no regular Bonnet–Myers contradiction, full-slit counterexample, or independent review is claimed here. The original PDF is unchanged and remains unuploaded.
