# Elementary four-dimensional Lorentzian counterexamples to Ricci–Schur

10 December 2026. Author specifically requested an explicit four-dimensional Lorentzian example with nonconstant Einstein coefficient, rather than the earlier five-dimensional critical Randers example or implicit profile IVP. Two exact elementary examples obtained. The simpler is a product of 2D Minkowski space and a unit round sphere, with a critical Randers deformation and exponential spacelike conformal factor. All assertions checked by actual direct symbolic canonical-spray and Ricci calculations at arbitrary base points and velocities. A short independent tensor calculation is given below. Not full-slit regular or a regular L-null-boundary spacetime. No PW assumption, completeness or novelty priority claim. Original Einstein–Killing manuscript and Lean tree unchanged.

## 1. Preferred simple example

Let M=R² x S², coordinates (t,v,theta,phi) with standard spherical charts, a=dt(y), d=dv(y), w angular velocity. Let gamma be the unit round sphere metric, h=dt²-dv²-gamma (signature +---), alpha=sqrt(h(y,y)), F=alpha+a. On the forward h-timelike cone a>0, h(y,y)>0, set

 L=-exp(4v) [a+sqrt(a²-d²-gamma(w,w))]².

Then
 Ric_L=-F²=exp(-4v)L,
 lambda(v)=exp(-4v), d lambda=-4 exp(-4v) dv nowhere zero.

In standard spherical coordinates gamma(w,w)=theta_dot²+sin²(theta) phi_dot². This is globally defined over the entire base M; use overlapping spherical charts at poles. The domain in each tangent space is an open convex cone. The Lagrangian is smooth and analytic there. Nonquadratic, non-Berwald (nonzero Einstein scalar times nonquadratic L cannot be the quadratic Ricci of a Berwald metric). Dimension exactly 4. The signature is (-+++).

Signature proof: on h-timelike cone, Hess_y alpha=h/alpha-y^flat⊗y^flat/alpha³ negative semidefinite with kernel span(y); F>0 and F_y(y)=F. Half Hessian of -F² is -F_y⊗F_y-F Hess alpha. Positive definite on ker F_y, a 3D complement to span(y); y timelike and orthogonal to that complement. Positive conformal multiplier preserves signature. At the A=h(y,y)=0 boundary F→a>0, L does NOT tend to zero; derivatives singular. Thus a legitimate regular conic Lorentzian pseudo-Finsler metric, not yet regular on a full causal closure or full slit.

## 2. Short invariant computation

Let xi=partial_t, beta=dt, b=dv, W=h^-1 b=-partial_v. Both xi and W are parallel for h, beta(xi)=1, h(W,W)=-1, beta(W)=0. L0=-F² has Levi-Civita spray G_h because h and beta are parallel. For L=exp(4v)L0, canonical spray (xddot+2G=0 convention) is G=G_h+D, where

 D=d y+alpha d xi-alpha F W.

Derive: standard conformal spray difference for sigma=2v is 2d y-L0 g0^-1 b, g0=half Hess L0. Inverting g0 on b gives L0 g0^-1 b=alpha F W-alpha d xi+d y (equivalently verify by multiplication). Thus D as stated. All h-horizontal covariant derivatives of D and div_y D vanish, since h,xi,W parallel and coefficient functions depend only on parallel fiber invariants.

Write l=alpha_y=y^flat/alpha, beta=dt, b=dv, N=bar∂D,
 N=d I+(y+alpha xi)⊗b+d xi⊗l-W⊗[(2alpha+a)l+alpha beta].
Use l(y)=alpha,l(xi)=a/alpha,l(W)=d/alpha, b(y)=d,b(xi)=0,b(W)=-1, beta(y)=a,beta(xi)=1,beta(W)=0. Rank-one trace identities give tr N=3d and tr N²=5d²+2(3alpha+a)F. Also b(D)=d²+alpha F. Therefore exact spray-difference Ricci formula gives
 Ric_L=Ric_h(y,y)+2D·bar∂tr N-tr N²
      =gamma(w,w)+d²-2aF
      =a²-alpha²-2a(alpha+a)
      =-F².
Here Ric_h(y,y)=gamma(w,w), since the unit round S² has Ric=gamma and constant negative scaling leaves its Ricci tensor unchanged. This short proof needs no previously derived PW or conformal radial formulas.

## 3. Alternative twisted example, same dimension

In coordinates (t,x,z,v), 0<x<pi, put B=dt(y)+cos x dz(y), A=B²-dx(y)²-sin²x dz(y)²-dv(y)². Then L=-exp(4v)(sqrt A+B)² is Lorentzian on B>0,A>0, and Ric_L=(1/2)exp(-4v)L. Nonconstant everywhere. This is the first example found this round; preferred version in section 1 is simpler and has no off-diagonal term. Direct symbolic check in rational coordinate u=cos x, h=(dt+u dz)²-du²/(1-u²)-(1-u²)dz²-dv², B=dt(y)+u dz(y), confirms the canonical spray and Ric=-F²/2 for all |u|<1. The candidate spray is G_h+alpha∇_y xi+D where xi=partial_t and D=d y+alpha d xi-alpha F W. The direct computation proves identity independently of prior unit-Killing formula. For signature use same argument as section 1 with h and B; xi is timelike unit. Same null-boundary limitation.

## 4. Verification and limitations

Actual container calculations: /tmp/schur4_rational.py and /tmp/schur4_simple.py both executed successfully, with direct Euler–Lagrange spray checks and full coordinate Ricci trace at arbitrary u, velocities, treating alpha as formal positive sqrt(A) and reducing numerator modulo alpha²-A. Rational coordinate u=cos x avoids spurious trigonometric simplification artifacts (an earlier equator-only check passed, but direct all-x trig simplification did not reduce to zero; replaced by rational all-coordinate check). Earlier flat Heisenberg candidate with sigma=-2 log v FAILED the curvature check, with residual -2 spatial velocity norm²/v²; discarded. Earlier simple conformal profile searches found no nonconstant solution; unnecessary now. The two final examples passed direct coordinate checks independently. The preferred invariant proof in section 2 is also elementary and short. No Lean verification, external review, or exhaustive literature-priority determination. The prior web searches located arXiv:2304.08933 (Ricci Schur for weakly Landsberg, full positive-definite slit) and arXiv:1705.11111 (constant Ricci singular Randers), but not this example. This answers the author's explicit 4D Lorentzian request; the classical full-slit problem remains open. Original Einstein–Killing manuscript unchanged.
