# Homogeneous conformal metrics: reduction to an angular ODE and obstructions

12 December 2026. Author explicitly permits an ODE-defined metric if this simplifies the full-slit counterexample, and requests Heefer thesis notation. These investigations seek that simplification using nonabelian homogeneous geometry. They give exact obstructions for several particular classes, but not a new simpler positive example. The positive navigation family is in [CONFORMAL-NAVIGATION-RIGIDITY](FINSler-RICCI-SCHUR-CONFORMAL-NAVIGATION-RIGIDITY.md).

Conventions throughout: A=TM_0, L=F², g_ij=(1/2) barpartial_i barpartial_j L, xddot^i+G^i=0, N_i^j=(1/2)barpartial_i G^j, Ric=R^i_ij y^j. Use p_i for dual momenta, H=(F*)²/2, y^i=H_{p_i}. The formulas for G and Ric in cotangent coordinates are those of ALGEBRAIC-DUAL-SEARCH.md:
    G=H_pp H_x-H_px H_p, N=G_p (H_pp)^(-1)/2,
    Ric=tr(G_x-G_p (H_pp)^(-1)H_px)
         -H_p dot (tr N)_x+H_x dot (tr N)_p-tr(N²).
All x-derivatives on the RHS hold p fixed. In particular no inversion of the Legendre map is necessary. A constant scaling of H scales Ric/(2H) as a function of momentum by the same scaling factor.

## 1. Three-dimensional Heisenberg character deformation

Use left frame
    e1=partial_1-x² partial_3/2, e2=partial_2+x¹ partial_3/2,
    e3=partial_3, [e1,e2]=e3.
Consider H=exp(-2 sigma(x)) h(p(e1),p(e2),p(e3)) with sigma=k x¹+l x² and h invariant under rotations in its first two arguments. Do not impose reversibility. At the identity and horizontal momentum (1,0,0), normalize h=1/2 by constant scaling; write c=h_3, d=h_33. Convexity implies d>c². The arbitrary Taylor jet of the homogeneous rotational energy is
    h=(p1²+p2²)/2+c p3 sqrt(p1²+p2²)+d p3²/2
          +e p3³/sqrt(p1²+p2²)+f p3^4/(p1²+p2²)+... .
Only these four jets enter the Ricci calculation.

The exact result at this unit momentum is
    Ric= -[1+2 c l+(2d-c²)l²]/[2(d-c²)].
The character's component k along the momentum disappears. This formula was computed with arbitrary c,d,e,f,k,l in the full coordinate Hamiltonian expression, not fitted to sample norms. A rotation in the horizontal plane rotates the character components and leaves the norm unchanged. Compare momenta parallel to the character and the two perpendicular orientations: the corresponding l values are 0 and ±sqrt(k²+l²). The mean of the perpendicular Ricci values differs strictly from the parallel value, since 2d-c²>0. Thus no nonzero character gives an Einstein metric in this rotational Heisenberg class, even without reversibility. This does not exclude arbitrary non-axisymmetric Heisenberg norms.

## 2. Arbitrary angular profile in an anisotropic abelian warp

Take x=(t,x¹,x²) and
    H=e^(-2sigma t) P² k(q)²/2,
    P²=e^(-2a t)p_1²+e^(-2b t)p_2², q=p_t/P.
Here sigma,a,b are constants and k is any smooth strongly convex positive profile, not a prescribed algebraic ansatz. Define
    zeta=k_q, m=k-q zeta, U=k k_qq, V=q U/m.
Full-slit regularity implies U>0,m>0 in this patch, and zeta increases from a strictly negative to a strictly positive axial slope. Use zeta as independent variable, with D=U', D2=U'', where prime is d/dzeta. In particular
    U V'=U+(zeta+D)V+V².                                  (2)
At t=0 rotate the transverse coordinates to align the momentum with the first axis. Write the symmetric warp-rate matrix in this frame as
    [[ell, kappa],[kappa, b0]],    ell+b0=a+b,
    kappa²=(ell-a)(b-ell).
Define the following polynomial (the Ricci ratio on the two-dimensional transverse space):
    R3= -(D²+2DV-2U D2+3V²+zeta²) ell²/4
        +(-U-V zeta+zeta²) ell b0
        -(D²+2DV+D zeta-2U D2+3V²+V zeta) ell sigma/2
        -zeta² b0²-(U+V zeta)b0 sigma
        -zeta(D+V+3 zeta) kappa²
        +(-D²-2DV-2D zeta+2U D2-3V²-2V zeta+zeta²) sigma²/4.   (3)
In the abelian three-dimensional case Ric/(2H)=e^(-2sigma t) R3. Formula (3) is the arbitrary-jet Hamiltonian calculation. To reproduce it at P=1, normalize k(q)=1 at the evaluation point, use X=p_t-q p_1 and expand the homogeneous energy through degree four in (X,p_2) with p_1 retained:
    h=(p_1²+p_2²)/2
      +c(p_1 X+X p_2²/(2p_1)-q p_2²/2-q p_2^4/(8p_1²))
      +d(X²-q X p_2²/p_1+q² p_2^4/(4p_1²))/2
      +e(X³/p_1-3q X² p_2²/(2p_1²))+f X^4/p_1².
The symbols c,d,6e,24f are derivatives of k²/2 at q. Use t derivative -2 sigma - (ell p_1+kappa p_2) partial_(p_1) -(kappa p_1+b0 p_2) partial_(p_2), twice for second base derivatives. Substitute c=zeta,d=zeta²+U, 6e=3 zeta U+k_qqq, 24f=3U²+4 zeta k_qqq+k_qqqq, with
    k_qqq=U(D-zeta), k_qqqq=U[(D-2zeta)(D-zeta)+U(D2-1)],
    q=V/(U+zeta V)
at k=1. The seven rate coefficients simplify to (3). Homogeneity under constant scaling of k then gives the expression without requiring k=1 for all q.

At the turning momentum zeta=0, put Gamma=(D²+2DV-2U D2+3V²)/4. Equation (3) reduces to
    R3=-(ell+sigma)[(ell+sigma) Gamma+U b0].
If a!=b, ell varies over a nontrivial interval. Constancy in ell forces Gamma=U from the ell² coefficient and then a+b+sigma=0 from the linear coefficient. Consequently R3=0 there. Thus for an Einstein metric lambda is identically zero. This applies to every smooth full-slit angular norm, even nonreversible, and excludes the whole unequal-rate fixed-shape abelian homogeneous class. It does not cover equal rates (the earlier compact angular ODE), arbitrary t-dependent angular shapes, or independent variable warp rates.

## 3. Four-dimensional solvable Heisenberg extension

This adds nonabelian transverse curvature, which might have compensated the preceding angular obstruction. On x=(t,x¹,x²,x³) take the Hamiltonian
    H=e^(-2sigma t) P² k(q)²/2, q=p_t/P,
    P²=e^(-2a t)[(p_1-K0 x² p_3/2)²+(p_2+K0 x¹ p_3/2)²]
                     +e^(-4a t) p_3².
Assume sigma!=0, a!=0, K0!=0, and a smooth regular full-slit norm. This is the solvable extension of the Heisenberg nilradical with derivation diag(a,a,2a); the dilation factor is a group character. If Einstein, the homothety implies lambda=C exp(-2sigma t).

Use zeta,U,V,m,D,D2 as above. At t=0 a transverse unit covector with vertical fraction r²=p_3²/P² has rate ell=a(1+r²). In the plane of this covector and the central axis the other diagonal rate is b0=3a-ell and off-diagonal rate satisfies kappa²=(ell-a)(2a-ell). The remaining horizontal direction has rate a. Its extra contribution beyond (3) can be computed without another curvature expansion. Its nonlinear-connection eigenvalue along the unit geodesic is exp(-sigma t) N0, where
    B0=(V-zeta)/2, N0=(sigma+a) zeta+(sigma+ell) B0.
Indeed its dual Hessian entry is exp(-2(sigma+a)t) k m, and N=-1/2 times its logarithmic derivative. Along a unit geodesic in the abelian warp, dot zeta=exp(-sigma t) U(sigma+ell), dot ell=-2 exp(-sigma t) zeta kappa². Thus its normalized contribution at t=0 is
    Rextra=sigma zeta N0-U(sigma+ell)[sigma+a+(sigma+ell)(V'-1)/2]
                +2 zeta kappa² B0-N0².

For clarity, adding the Heisenberg spatial dependence to this warp calculation adds just the transverse Ricci term
    K0² m²(-1/2+r²).
One way to see the decomposition is to use transverse Riemannian normal coordinates at the fixed t-slice. The first transverse base derivatives of H vanish. The pure transverse second derivatives have exactly the curvature of the Berwald norm on the product of a line with the transverse Riemannian space, whose Ricci contribution is Ric_N(y_perp,y_perp); here |y_perp|=m on the unit co-sphere. The Heisenberg Riemannian Ricci eigenvalues are -K0²/2,-K0²/2,+K0²/2. The remaining mixed derivatives are linear in the transverse covariant derivative of the symmetric warp-rate operator S=diag(a,a,2a). By rotational invariance of the norm in the transverse frame their scalar contractions are combinations of div S dot p_perp, d tr S dot p_perp, and (nabla_(p_perp) S)(p_perp,p_perp). All vanish: trace is constant, each left-invariant basis vector has nabla_ei ei=0, and the Riemannian Euler equation of the Heisenberg slice conserves the vertical component and horizontal length. The latter implies constancy of <S p_perp,p_perp> along the slice geodesic, giving the third zero contraction. Thus at t=0
    Ric/(2H)=R3+Rextra+K0² m²(ell/a-3/2).                (4)

The full-coordinate polynomial jet calculation of (4), at two different arbitrary rational fourth jets of the shape, with generic nonzero components in both horizontal and vertical directions, gave exact agreement (values approximately -1.8521510403950272 and -3.3614721631156064). This complements the structural decomposition and algebra.

### The angular ODE and the obstruction at the turning direction

Constancy of (4) in ell first forces its quadratic coefficient to vanish:
    -D²-4DV+4D zeta+2U D2+4U-6V²+4V zeta+6 zeta²=0.    (5)
Together with (2) and U'=D, this is a regular first-order ODE in (U,D,V) on U>0. For a reversible profile at zeta=0, V=D=0; the unique solution is V=zeta, U=U(0)-zeta², D=-2zeta, which is Riemannian. The following argument also excludes asymmetric profiles.

Let T=K0² m²; importantly m is k-q k_q, **not** m/k. T'= -2VT/U. After eliminating D2 by (5), the remaining two coefficients of (4) are
    C1+T/a=0,                                              (6)
    C0-3T/2=C,                                             (7)
where
    C1=-(6a D zeta+8a(U+V zeta)+4a zeta²
          +5sigma D zeta+4sigma(U+V zeta)+6sigma zeta²)/2,
    C0=-2a² zeta²+2a² D zeta-4a sigma(U+V zeta)
           -(3/2)sigma² D zeta-2sigma²(U+V zeta)-sigma² zeta².

Suppose C!=0. At pure t momenta the unit speed is dot t=±a_± exp(-sigma t), where a_± are the positive limiting slopes of k at ±infinity. The screen Jacobi lengths scale as exp((sigma+a_i)t), with a_i=a,a,2a, so C=-a_±² (6a²+4a sigma). The two slopes must agree; normalize them to 1 by a constant overall norm scale. Then C=-6a²-4a sigma, so a(3a+2sigma)!=0.

Since zeta ranges between -1 and 1, use zeta=0. Equations (6),(7) give exactly
    U(0)=2a/(2a+sigma), T(0)=4a².
Here 2a+sigma!=0, since T>0, and U>0. Differentiate (6),(7), using (2),(5),U'=D,T'=-2VT/U, and evaluate at zeta=0. The resulting two homogeneous linear equations are
    0=-(14a D+9sigma D+24a V+12sigma V)/2,
    0=-(-4a² D+8a sigma D+7sigma² D-24a² V-4a sigma V+4sigma² V)/2.
Their determinant is
    -(2a+sigma)(30a²+37a sigma+12sigma²).
The second factor is positive for sigma!=0 (discriminant -71 sigma²); hence D(0)=V(0)=0. Ordinary uniqueness for the regular ODE (2),(5) now yields the Riemannian profile U=U(0)-zeta², V=zeta, D=-2zeta. Indeed from U=k k_qq and V=q U/m, the identity V=zeta gives q U=zeta(k-q zeta); solving yields k² quadratic in q (or reconstruct k from d log k/dzeta=zeta/U). This makes the original metric Riemannian, contradicting nonconstant lambda by ordinary Schur. Alternatively the full-slit normalized endpoints require U(0)=1, and its displayed value forces sigma=0.

Therefore no nonconstant Einstein coefficient is possible in this fixed-shape solvable Heisenberg extension, even for smooth nonreversible norms. The result uses regular ODE uniqueness, not a singular endpoint shooting assumption.

## 4. Checks, scope, and next direction

The three-dimensional Heisenberg formula and all seven arbitrary-jet rate coefficients in (3) were actually computed with SymPy. The four-dimensional arbitrary-jet formula was obtained using the extra-screen calculation; a full symbolic four-dimensional computation exceeded the execution limit, so it was replaced with the structural decomposition and two exact independent full-coordinate jet checks. The determinant and other algebraic reductions above were checked symbolically. During development an attempted endpoint calculation mistakenly used m/k in place of m in the transverse curvature term; it is discarded. The final turning-direction proof uses T=K0² m² and does not rely on that endpoint calculation.

The new regular ODE is useful because it rules out a natural nonabelian compensation mechanism without numerical shooting or analytic endpoint theory. It does not eliminate varying angular shapes, arbitrary nonrotational homogeneous norms, or more general nonabelian geometries. In the abelian unequal-rate case, allowing time-dependent independent rates adds terms linear in their derivatives to (3), and cannot change the quadratic angular coefficient. This suggests that fixed-shape reversible anisotropic variants are too rigid; a nonreversible varying-shape construction would be a different problem. No claim is made for all such metrics.

No simpler full-slit counterexample specified by a single regular ODE was found. The original scalar-majorant construction is still the preferred main example. Independent mathematical review and literature priority checks of the new restrictions remain pending.
