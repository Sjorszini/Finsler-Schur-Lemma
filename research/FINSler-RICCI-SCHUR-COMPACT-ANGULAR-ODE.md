# Compact angular ODE for a planar fixed-shape full-slit candidate

12 December 2026. Goal: replace the spherical two-variable analytic convergence proof by ordinary ODE existence and an endpoint regularity argument. This note gives a new exact reduction to a compact interval with no interior singularity, and proves several obstructions. It does NOT supply a new full-slit counterexample. The existing spherical construction remains the established candidate pending independent review.

## 1. Ansatz and conventions

Let x=(t,x2,x3) and F=exp(sigma(t)) F0(y), where F0 is a smooth strongly convex positive Minkowski norm on the entire slit, invariant under O(2) on the last two coordinates. Do not assume reversibility initially. Put h=sigma', and assume h nonzero and h'=c h² with c constant. In the thesis convention the spray is G^i=h(2 y^1 y^i-L0 g0^{i1}), L0=F0². Thus the Ricci scalar is h' A(y)+h² B(y), and the Einstein condition is equivalent to Ric/L=C exp(-2 sigma) h² for a constant C. This coefficient is nonconstant precisely when C is nonzero and c!=1.

Use unit-speed geodesics, so Ric is the trace of the Jacobi endomorphism. The use of Jacobi fields avoids computing the full coordinate spray derivatives. The dual norm F0* is rotationally invariant. For a covector with P=sqrt(p2²+p3²)>0 put q=p1/P and write

    F0*(p)=P k(q),  k>0,  k''>0,  m=k-q k'>0.

Here derivatives of k are with respect to q. The conditions on k and m are exactly positivity and strong convexity on this open dual patch. For full-slit smoothness, the two axial slopes a_+,a_->0 exist and

    k(q)=a_+ q+b_+/q+O(q^-3)       as q -> +infinity,
    k(q)=a_- |q|+b_-/|q|+O(|q|^-3) as q -> -infinity,

with b_+,b_->0. Smooth rotational invariance gives even expansions of the normalized profiles in inverse slope; for real analyticity the expansions converge. Smooth full-slit profiles also admit these asymptotic expansions to every finite order with differentiated remainders.

## 2. Conserved momentum and Jacobi lengths

The Hamiltonian is H=exp(-2 sigma) (F0*)²/2. On H=1/2, translations conserve P and the transverse momentum direction. The unit constraint gives exp(sigma)=P k. Hamilton's equations give

    dot p1=h,   dot q=h/P,   dot t=exp(-sigma) k',
    ddot q=(h/P)² c k'/k.

Choose p3=0, p2=P. The translation fields partial_2, partial_3 are Jacobi fields. Their projections to the orthogonal screen are partial_2-P Y and partial_3, where Y is the unit geodesic velocity. Reflection in the momentum plane preserves the dynamical derivative; the two normalized screen lines are therefore parallel wherever the fields are nonzero.

The dual fundamental tensor has plane block

    exp(-2 sigma) [ (k',m) tensor (k',m)
                    + k k'' (1,-q) tensor (1,-q) ],

and transverse entry exp(-2 sigma) k m. Its plane determinant is exp(-4 sigma) k³ k''. Its inverse is the primal fundamental tensor. Consequently the signed lengths of the projected translation fields are P b1 and P b2, where

    b1=k'/sqrt(k k''),    b2=sqrt(k/m).

The first is signed to allow its simple zero when the geodesic turns in the t coordinate. The squared length is P² b1². On the nonzero-field patches the trace Jacobi equation gives Ric=-(ddot b1/b1+ddot b2/b2). Substitution into the Einstein equation gives the exact angular ODE

    k² (b1''/b1+b2''/b2)
      + c k k' (b1'/b1+b2'/b2) = -C.                    (1)

The axial expansions yield -C=2c a_+²=2c a_-². If c=0 then C=0 and the construction is Ricci-flat. Otherwise the slopes must coincide; by a linear coordinate scaling normalize both to one, so -C=2c. The case c=1 gives constant Einstein coefficient and is irrelevant to a counterexample.

## 3. Compact, interior-regular ODE

Use p=k'(q) as the independent angular variable (not the full covector). It increases strictly from -1 to 1. Set

    U=k k'',       V=q U/m.

From now on a prime on U,V means d/dp. Since dp/dq=U/k,

    V'=(U+(p+U')V+V²)/U.                               (2)

The Ricci ODE (1) is equivalent to

    -2 U U''+(U')²+4c U+2(1-c)p U'
      +(2c-1)p² + [2(c+1)p+2U']V+3V² = 8c.            (3)

This is a three-dimensional first-order system after adjoining U'. It has a smooth rational right side everywhere U>0, including p=0, where the signed translation length b1 vanishes. No angular derivative loss or functional-analytic convergence theorem occurs in the interior.

For the algebra, put L2=k b2_q/b2=(p+V)/2. Direct differentiation gives

    k² b1_qq/b1 = -U U''/2+(U')²/4-U+p U'/2,
    k b1_q/b1 = U/p-U'/2,
    k² b2_qq/b2 = U L2'-p L2+L2².

The apparent p denominator in the second line cancels in (1). Equation (2) follows by differentiating V=q U/m, using m_q=-q k''. Substitution yields (3). An independent SymPy differentiation of arbitrary k(q) verified exactly that the residual of (2) is zero and the left side of (3) equals four times the left side of (1). This is an identity of arbitrary jets, not a finite numerical check.

## 4. Exact endpoint problem and reconstruction

Smooth full-slit regularity requires at p=±1

    U=0, U'(1)=-2, U'(-1)=2, V(1)=1, V(-1)=-1,

and U>0 on (-1,1). In the analytic class U,V extend analytically to the endpoints. Indeed inverse squared slope is a regular analytic coordinate there, since a_±=1 and b_±>0. Reversibility would give U even and V odd. A priori do not impose it.

Conversely, an analytic solution of (2)-(3) with those endpoints, U>0, and U+p V>0 on the interior reconstructs a full-slit norm as follows:

    k(p)=k(0) exp(integral_0^p r/U(r) dr),
    q(p)=k(p) V(p)/(U(p)+p V(p)).

The equation for V gives dq/dp=k/U, so q strictly increases, k_q=p, and k k_qq=U. Also m/k=U/(U+p V)>0. Near p=1, k=(1-p)^(-1/2) times a positive analytic unit; q/k=V/(U+pV) tends to 1. Thus q tends to +infinity, inverse squared slope is an analytic coordinate, and the normalized axial profile k/q=(U+pV)/V is analytic in that coordinate. The other endpoint is analogous. The first inverse-slope correction is positive because U=2(1-|p|)+O((1-|p|)²). This gives strong convexity also at the axial directions. The dual norm and its Legendre dual are therefore regular everywhere on the slit. Substituting (2)-(3) proves the Einstein identity off the axes and turning direction; continuity extends it everywhere. If c!=0,1, this would be the desired new example. This is a genuine finite-dimensional boundary-value problem, not an ordinary initial-value existence theorem alone.

## 5. Exact obstructions

Let delta=1-p. Write

    U=2 delta+a2 delta²+a3 delta³+...,
    V=1+b1 delta+b2 delta²+....

At degree one equations (2)-(3) give

    2 a2-3 b1-1=0,
    2 a2 c-4 a2+b1 c+2 b1-c+2=0.

For c!=1 this implies a2=1/2, b1=0. At degree two,

    a3=-(3c+1)/(12(c-3)), b2=-(c-1)/(4(c-3)).

At the next degrees,

    a4=-(21c²-5c-24)/(192(c-5)(c-3)),
    b3=-(3c²-3c+8)/(48(c-5)(c-3)),
    a5=-(501c^4-1951c³+1407c²+2991c-3236)/
          (9600(c-7)(c-5)(c-3)²),
    b4=-(39c^4-69c³+93c²-971c+1196)/
          (1920(c-7)(c-5)(c-3)²).

These follow by solving the two linear equations at each successive degree; at c=3,5,7 the corresponding equations are inconsistent (the relevant numerator does not vanish). Hence these three values cannot give even a smooth full-slit profile.

### A global obstruction for 0<c<1 (without assuming reversibility)

Set A=U'+p+V. The preceding endpoint coefficients imply A=-2 delta+O(delta²), so A<0 immediately to the left of p=1. Equation (2) is V'=1+VA/U. While A<0 and 0<=p<1, integration backwards from V(1)=1 gives V>p, since V remains positive and (V-p)'<0. Likewise U'<-p-V<-2p, so U>1-p².

At a first hypothetical zero of A while moving leftward, V'=1 and U'=-p-V. Substitution in (3) gives exactly

    U A'=2c(p²+pV+U-2)-p²+V²+2U.

For 0<c<1, using V>=p and U>=1-p², its right hand side is at least 2(1-c)(1-p²)>0. This contradicts A'<=0 at a zero approached from negative values on its right. Thus A<0 throughout [0,1), and V(0)>0. Apply the same argument from the other pole to the reflected solution U(-p), -V(-p); the equations and endpoint data are invariant under this reflection. It gives V(0)<0. Contradiction. The obstruction uses only smooth endpoint Taylor expansions and elementary ODE inequalities, not reversibility or analyticity.

Consequently any successful rotational fixed-shape ansatz with nonconstant Einstein coefficient must have c<0 or c>1, with c=3,5,7 also excluded. This does not exclude arbitrary planar profiles depending on t and direction independently.

## 6. Exploratory numerical shooting and limitations

Integrated (2)-(3) backwards from p=1-delta using the above Taylor coefficients through U degree 5 and V degree 4, scipy solve_ivp, rtol=1e-10, atol=1e-12, maximum step .01. Stopped if U reached 1e-8. For reversible candidates both U'(0)=0 and V(0)=0 are required. Sample results with delta=.005:

    c       U(0)       U'(0)      V(0)
    -1      2.45831   -2.87541    .86093
    0.5     2.59418   -3.29448    .93422
    1.5     2.79010   -3.85583   1.04449
    2.5     3.53259   -5.77203   1.49683
    3.3      .26644    3.80506   -.03460
    3.35     .71983    2.04136    .05479
    3.45    1.25422     .25072    .24313
    3.5     1.43082    -.30146    .31759

Some values near c=3 or 5 on the high side lose U>0 before the equator. Repeating the runs near c=3.3--3.5 with delta=.01 and .0025 gave close values. No simultaneous zero was found. These are exploratory finite-precision computations from truncated singular endpoint data, not certified ODE continuation, and do not rule out other c, non-reversible or merely smooth solutions. For large c the truncation and integration can be particularly unreliable near the singular pole. An earlier unnormalized equator shooting attempt inadvertently imposed a unit axial slope in addition to two independent equatorial normalizations; it was discarded. The compact system avoids that over-normalization.

The analytic boundary-value problem is substantially simpler than the original two-variable convergence proof *if* a regular solution can be proved to exist. At present it does not replace the spherical proof. Next step: allow a varying angular shape rather than spend all effort on the fixed-shape shooting problem, or seek a geometric comparison theorem for the remaining c intervals. No independent review, formal verification, or new full-slit construction is claimed.
