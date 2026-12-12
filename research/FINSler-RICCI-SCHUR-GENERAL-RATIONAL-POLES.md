# A nonspherical obstruction to rational full-slit Einstein metrics in dimension three

12 December 2026. The author clarified that further work should seek a genuinely simpler counterexample, not merely prepare the existing paper. A new search for elementary nonspherical rational Lagrangians led to the following general pole obstruction. This is a negative result for a class of candidate metrics, not a simpler counterexample. No independent review or exhaustive priority check.

## Theorem

Let L=F² be real analytic and positive strongly convex on the full slit of a connected 3-dimensional base domain. Assume L is locally rational in the induced velocity coordinates, with real analytic base-dependent polynomial numerator and denominator of fixed finite degree. If Ric_L=lambda(x)L, then lambda is constant. On the nonzero-coefficient region L is quadratic in velocity, hence Riemannian. In particular, a non-Riemannian counterexample in dimension three cannot have a rational squared norm.

No symmetry or reversibility hypothesis is needed. The key lemma also works in arbitrary dimension at a generic pole whose defining homogeneous polynomial has nondegenerate Hessian there. In particular products of positive-definite quadratic denominator factors are excluded in all dimensions n>=3. The three-dimensional conclusion uses elementary geometry of complex plane curves. This does not exclude arbitrary nonrational algebraic norms, nonanalytic base dependence, or arbitrary higher-dimensional rational metrics.

## 1. Cancellation at a moving complex pole

Work in local coordinates complexified in x,y, away from y=0. Suppose locally

    L=h/q^m,

where m>=1 is an integer, q is a homogeneous polynomial in y of degree d>=2, h is homogeneous of degree md+2 and analytic in a neighborhood of a point with q=0 and h!=0. Allow q to depend on x; this is important. Assume q_y!=0 and q_yy invertible at the pole. Write n=q_y as a column covector, J=(m+1)d+1, alpha=m(m+1)h. Let

    M=q h_yy-m h q_yy-m(h_y n^T+n h_y^T).

Here superscript T is ordinary matrix transpose, not Hermitian conjugation. Direct differentiation gives

    q^(m+1) L_yy = M+(alpha/q)n n^T =: A,
    M y=q h_y-m J h n.                                  (1)

The second equality is Euler homogeneity. At q=0, M is invertible: if M v=0, contracting with y yields n^T v=0. Then q_yy v=-(h_y^T v/h)n. Since q_yy y=(d-1)n and q_yy is invertible, v is proportional to y. But M y=-m J h n!=0 at the pole, so v=0.

Equation (1) shows, identically in a neighborhood,

    ell := n^T M^-1 n / q
         = (n^T M^-1 h_y-d)/(m J h).

Thus ell extends analytically across q=0. There n^T M^-1=-y^T/(m J h), so n^T M^-1 h_y=-(md+2)/(m J). Hence

    1+alpha ell = -(m+2)/(m J²) != 0       at q=0.        (2)

The rank-one inversion formula yields

    A^-1 = M^-1 - alpha/(q(1+alpha ell)) M^-1 n n^T M^-1.

Although this inverse can have a simple pole, the canonical spray RHS has just the structure needed to cancel it. Use the author's full-spray convention xddot+G=0, g=L_yy/2; the canonical equation is L_yy G = y^k L_{x^k y} - L_x. Write a=y^k h_{x^k}, b=y^k q_{x^k}. Multiply the RHS by q^(m+1) to obtain

    S=q(a_y-2h_x)-m[a n+b h_y+h(b_y-2q_x)]
             +(alpha b/q)n.                            (3)

Choose an analytic vector v near the point such that n^T v=b (one component of n is nonzero). Then S-A v=R is analytic, since the singular terms cancel. Moreover at q=0,

    y^T S_regular = -m J h b = y^T M v,

using the homogeneities of h and b (degrees md+2 and d+1). Thus y^T R=0 at q=0, and (1) gives n^T M^-1 R=0 there. As q=0 is a smooth analytic hypersurface, n^T M^-1 R is divisible locally by q analytically (take q as one local coordinate). Now (2) and the inversion formula show

    G=v+A^-1 R

extends analytically across the moving pole, jointly in x,y. All its derivatives and its spray Ricci trace therefore extend too. This proves the cancellation lemma.

In particular, at any real base point admitting such a genuine complex velocity pole, a rational identity Ric_L=lambda L with lambda!=0 is impossible: the left side is holomorphic near the pole and the right side is not. Rational equality on the real open slit is rational equality over C by clearing denominators. No positivity assumption is used at complex velocity directions.

## 2. Why every nonlinear irreducible plane-curve factor has a suitable point

Fix a real base point. Let p(y) be an irreducible homogeneous polynomial over C of degree >=2 in three variables. Its projective zero curve has a smooth point; the smooth locus is nonempty and dense (characteristic zero). At a smooth point y let n=p_y. Choose a vector v tangent to the cone, linearly independent of y, and u with n^T u!=0. Euler homogeneity p_yy y=(deg p-1)n gives in the basis y,v,u a Hessian determinant proportional to

    -((deg p-1)n^T u)^2 * v^T p_yy v.

If this vanishes identically along the smooth curve, its tangent projective line is locally constant. Indeed along a local analytic parametrization y(t), take v=y'(t) independent of y. Then n'=p_yy v annihilates both y and v (by Euler and the assumed zero). Thus n' is proportional to n, the projective normal is constant, and the smooth arc lies in a fixed projective line. An irreducible polynomial vanishing on an open arc of a projective line has that line as a factor, contrary to degree >=2. Consequently p_yy is nondegenerate at a generic smooth point. This elementary argument is the reason dimension three is special here; higher-dimensional projective hypersurfaces can have degenerate projective Gauss maps.

If q=p times other homogeneous factors nonzero at the point, the tangent Hessian v^T q_yy v is just the product of those factors times v^T p_yy v. Euler's identity for q (now of its own degree) then gives nondegenerate q_yy at the same generic points.

## 3. Handling the base-dependent rational representation

Work on a connected small real analytic coordinate patch, with coefficients complexified locally. Homogeneity allows a homogeneous numerator and denominator: in any rational presentation take highest homogeneous parts and use L(ty)=t²L(y). Reduce the fraction over the field of meromorphic functions of the base variables. Factor its denominator into square-free homogeneous polynomials Q_m with multiplicities m. No choice of individual algebraic root branches in the base is needed. Clear scalar coefficient denominators, and restrict to generic real base points where all such coefficients are analytic, all degrees are unchanged, the Q_m remain square-free and mutually coprime, and the reduced numerator remains coprime to them.

For clarity these generic conditions follow from ordinary one-variable resultants: choose one fixed real linear velocity-coordinate change so each of the finitely many nonzero homogeneous polynomials has nonzero coefficient at its highest power of y1 over the coefficient field. The leading coefficients are then independent of y2,y3. Coprimality in the polynomial ring is equivalent to coprimality as polynomials in y1 over the field of rational functions in y2,y3 (no nontrivial content). Square-freeness is tested using the y1 derivative, since each factor depends on y1 and characteristic is zero. The relevant resultants are nonzero polynomials in y2,y3 with meromorphic base coefficients. Avoid the zero or pole sets of a nonzero coefficient of each such resultant. This gives a dense open set of real base points. The resulting polynomials over C are square-free and coprime.

A specialized genuine linear denominator factor is impossible for a full-slit analytic metric in n>=3: a complex homogeneous linear form has a nonzero real kernel vector (two real linear equations at most). At that real vector L is analytic, so numerator=denominator times its local holomorphic extension holds near the point. The numerator then vanishes along an open subset of the complex hyperplane, forcing divisibility by the linear factor. This contradicts coprimality of the specialized representation. This argument also handles intersections with other factors.

Now suppose the reduced denominator is nonconstant at a generic point where lambda!=0. Choose one irreducible complex factor p of some specialized Q_m; it is nonlinear by the preceding argument. By section 2 choose a generic smooth complex point of p=0 where all other factors and the numerator are nonzero, and where the Hessian of Q_m is invertible. These conditions can be imposed simultaneously: coprime polynomials do not vanish identically on the irreducible plane curve, and their exceptional sets are proper. Take q=Q_m, which has analytic coefficients on the base patch, and h=L Q_m^m, which is an analytic unit near the chosen point. The cancellation lemma applies and contradicts lambda!=0.

Thus the reduced denominator is constant over the coefficient field on any connected patch with a nonempty open nonzero-lambda set. Alternatively, at generic real points of the nonzero set L is a polynomial; the third vertical derivatives then vanish throughout that set by continuity. A two-homogeneous polynomial is quadratic. Nondegeneracy and positivity give a Riemannian metric on lambda!=0. Ordinary Riemannian Schur gives d lambda=0 there. On the interior of lambda=0 its differential also vanishes, and continuity handles boundary points. Connectedness yields the claimed constancy.

The same proof applies to rational presentations in any dimension if the generic genuine denominator factors have nondegenerate Hessian at smooth complex points, as is true of products of positive-definite quadratic forms. One further corollary in dimension three: if the canonical spray is rational in velocity with analytic base-dependent coefficients, so is Ric; on lambda!=0 the Einstein equation makes L rational, and the theorem applies. Thus a non-Riemannian full-slit analytic Einstein counterexample must have genuinely nonrational spray as well.

## 4. Executed checks and limitations

[Exact script](scripts/schur_general_rational_poles.py) evaluates the full canonical spray from moving quadratic and quartic denominators at a rational base point, retaining full y derivatives before restricting to y=(1,z,0). For pole orders 1 and 2, the denominators of all three spray components are coprime to the specialized pole polynomial, even though L has genuine poles there and the base derivatives of q are nonzero. It also checks the universal determinant factor in (2), and the direct polynomial canonical equation. All four moving-pole tests passed. The general proof above, rather than those finite tests, is the basis for the theorem.

The earlier spherical rational obstruction is now contained in this 3D result whenever the full Lagrangian is rational in the induced velocities (the older nonreversible unsquared-angle/log-rational theorem can cover other classes too). Search of related literature found work on m-th-root metrics, rational sprays and almost-rational metrics (e.g. arXiv:2101.01764); those results concern specified classes and do not by themselves establish the general pole argument here. No exhaustive priority claim is made. Independent mathematical review is required, especially of the moving-pole and generic specialization arguments.

Practical implication: stop searching for rational Lagrangians in dimension three, including nonspherical quartic-over-quadratic examples. A finite expression, if obtainable, would have to involve nonrational angular dependence, or use a genuinely different geometric mechanism. The existing scalar-majorant construction remains the preferred full-slit example; this work has not replaced it.
