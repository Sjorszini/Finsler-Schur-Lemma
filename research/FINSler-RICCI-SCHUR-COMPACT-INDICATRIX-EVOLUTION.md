# Varying angular shapes in compact indicatrix coordinates

12 December 2026. Follow-up to the author's request for an ODE-defined regular counterexample with genuinely varying angular shape, in Heefer's thesis notation. New results: a compact primal-indicatrix formulation with a curvature formula regular at both axes and the turning direction; exact tests of simple varying-shape families; and a nonquadratic third-order base jet with nonzero Einstein coefficient and its first derivative, improving the previous second-order jet. The fourth-order compatibility condition fails for this new jet. **No new exact Einstein metric on a base neighborhood or unconstrained ordinary ODE existence theorem has been obtained.**

## 1. Compact unit indicatrix

Let x=(t,x^A) belong to an interval times a two-dimensional space form of sectional curvature K, with Riemannian metric gamma_AB. Use L=F², g_ij=(1/2) barpartial_i barpartial_j L, full spray xddot^i+G^i=0, N_i^j=(1/2) barpartial_i G^j and Ric=R^i_ij y^j. Use p_i for cotangent momenta. We make the rotational/transverse-isometry ansatz that on the F-unit indicatrix

    zeta=y^t,    m(t,zeta)=sqrt(gamma_AB y^A y^B),    M(t,zeta)=m(t,zeta)^2.

For simplicity first normalize the axial longitudinal unit velocities to ±1. This is possible for reversible profiles by changing the base coordinate t; it is a restriction for nonreversible metrics. The same interior formulas work for moving asymmetric endpoints zeta_-(t)<0<zeta_+(t). Assume M>0 in the interior, M=0 with simple zeros at the endpoints, and M is analytic there (smooth is sufficient for smooth norms). Define

    A=M-zeta M_zeta/2,
    B=M_zeta²/4-M M_zetazeta/2.

Then m_zetazeta=-B/M^(3/2). In the interior, B>0 is strict concavity of the positive meridian radius m. Together with the simple positive-side zeros, B>0 and the interior position of the origin imply a smooth strictly convex unit body with positive second fundamental form. Indeed the graph of m is concave, the rotational transverse curvature has the sign of 1/m, and at an axis the graph can be inverted analytically as zeta=zeta_±+c m²+... with c nonzero of the correct sign. Radial rays meet the boundary transversely since the origin is strictly interior. Its Minkowski functional is thus a full-slit smooth strongly convex Finsler norm (analytic if M is analytic), determined implicitly by

    gamma_AB y^A y^B / F² = M(t,y^t/F),

with the ray-intersection branch F>0. This specifies the norm without taking any Legendre inverse.

## 2. Flow and screen lengths

On a unit geodesic, the transverse momentum norm P=sqrt(gamma^AB p_A p_B) is conserved, and the transverse geodesic direction is parallel for gamma by the transverse Euler equation. Put q=p_t/P and write the dual norm F*=P k(t,q). Then

    zeta=k_q,    m=k-q k_q,    q=-m_zeta,    k=m-zeta m_zeta=A/sqrt(M),
    r=k_qq=-1/m_zetazeta=M^(3/2)/B.

Here m is considered a function of t,zeta, and the last equality gives the change of angular coordinate. The strict concavity gives the invertibility of q=-m_zeta. The Hamiltonian (F*)²/2 gives, on the unit level, dot t=zeta, dot q=-k_t, where k_t holds q fixed and equals m_t at fixed zeta. Differentiating q=-m_zeta along the flow gives the exact vector field

    W=zeta partial_t+Z partial_zeta,
    Z=-(zeta m_tzeta-m_t)/m_zetazeta
      =[M(zeta M_tzeta-M_t)/2-zeta M_zeta M_t/4]/B.

In particular Wk=0, as follows also from P k=1. The planar translation Jacobi fields projected orthogonally to the unit geodesic have signed lengths P b1 and P b2, where

    b1=zeta sqrt(-m_zetazeta/k)=zeta sqrt(B/(M A)),
    b2=sqrt(k/m)=sqrt(A/M).

This follows by inverting the plane block of the dual Hessian (see PLANAR-INTEGRAL-EVOLUTION, section 1). Reflection in the momentum plane preserves the dynamical derivative, so the normalized screen lines are parallel. For the curved transverse space, replace the transverse translation by an isometry Jacobi field whose length along the transverse Riemannian geodesic is S_K(theta), with S_K''+K S_K=0 and dot theta=m. The other screen length is unchanged. The mixed derivatives in W²(b2 S_K)/(b2 S_K) cancel since b2² dot theta=k is conserved. Thus

    Ric/L = K M - R,
    R=W² b1/b1+W² b2/b2.                                  (1)

The formula is evaluated at unit vectors, so Ric is precisely the two-homogeneous Ricci scalar in the thesis convention. For all other velocities the normalized ratio is unchanged.

## 3. Remove the turning-direction and axis singularities from the curvature formula

The division by b1 in (1) is undesirable at zeta=0. Use the conservation Wk=0. Write

    ell1=(1/2) W log(-m_zetazeta),   ell2=-(1/2) W log m.

Then W b1/b1=Z/zeta+ell1, W b2/b2=ell2. The only possible division by zeta in R is
    (W Z+2 Z ell1)/zeta.
If C=zeta m_tzeta-m_t, then Z=-C/m_zetazeta, and W C=zeta(zeta m_tt zeta-m_tt+Z m_tzetazeta). Thus

    (W Z+2 Z ell1)/zeta
       = -(zeta m_tt zeta-m_tt+Z m_tzetazeta)/m_zetazeta.

In particular there is NO turning denominator. The exact formula is

    R= -(zeta partial_zeta m_tt-m_tt+Z partial_zeta² m_t)/m_zetazeta
            + W(ell1+ell2)+ell1²+ell2².                    (2)

The fixed axial endpoints are also regular in this expression. To make this explicit write M=(1-zeta²) a(t,zeta), a>0, and let u=m_t/m, v=m_tt/m=u_t+u². These are smooth to both endpoints. Put

    D1=-M M_zeta/(2B)=m_zeta/m_zetazeta,
    D0=-M²/B=m/m_zetazeta,
    Z=-zeta D1 u-D0(zeta u_zeta-u),
    ell1=(W log B)/2-3(W log M)/4,
    ell2=-(W log M)/4.

The first term of (2) becomes
    -zeta D1 v-D0(zeta v_zeta-v)
         -Z(u+2D1 u_zeta+D0 u_zetazeta).

The only remaining log derivative that appears singular at the axes is W log M, but Z has a factor M and M_t/M is smooth. Thus
    W log M=zeta M_t/M+(Z/M) M_zeta
is regular all the way to ±1. B has positive endpoint values M_zeta²/4. Therefore (2) is a single explicit curvature formula in t,zeta with smooth coefficients on the entire compact interval, including the turning point and both poles. It involves angular derivatives but no division by zeta or 1-zeta². It extends to nonreversible fixed-endpoint shapes, and (2) also holds in the interior for moving endpoints. We do not claim that the corresponding acceleration equation is uniformly invertible: section 5 explains the remaining obstruction.

At the axes zeta=±1, the translation screen lengths are proportional to |M_zeta(t,±1)|^(-1/2). The unit longitudinal speed is ±1, so the normalized Ricci trace at the axes is
    lambda_axis= 2[(partial_t² M_zeta)/(2 M_zeta)
                         -3(partial_t M_zeta)²/(4 M_zeta²)]
evaluated at each endpoint (n=3). One can equally obtain this by taking the endpoint limits in (2). For reversible shapes the two axial values coincide automatically.

## 4. Exact tests of finite-dimensional varying shapes

Test the following three implicit algebraic norms, using the original equivalent screen formula (1) or its logarithmic form. At a fixed slice write M=A0(t) S(zeta,c(t)), with A0>0, a=A0'/A0, b=c', aa=a', bb=c''. (A0 here is the transverse scale, not the A in section 1.) The Einstein residual Ric/L-lambda at a fixed zeta is linear in the seven quantities

    aa, bb, a², ab, b², K A0, lambda.

Indeed the angular ratios in b1,b2 are independent of A0, and Z is linear in a,b. The geometric curvature term K M=K A0 S. For each shape, sample these coefficient rows at rational zeta. With exact rational arithmetic, the following ranks were obtained:

  * S=(1-zeta²)(1+c zeta), at c=1/5: rank 7 (flat case after dropping K A0: rank 6).
  * S=(1-zeta²)(1+c zeta²), at c=1/5: rank 7 (flat: rank 6).
  * S=(1-(zeta-c)²)(1+(zeta-c)²/5), at c=0 and c=1/7: rank 7 (flat: rank 6).

The last is a nonreversible longitudinal translation of a fixed nonround indicatrix combined with transverse scaling; its endpoints move, c±1. All sampled points used in the test lie strictly inside the respective indicatrix interval and avoid zeta=0. The coefficient rows are rational functions of c. A nonzero minor at one value is a nonzero rational function, and hence is nonzero outside a finite exceptional set. If a smooth Einstein solution had nonconstant c(t), there would be an open interval where c'!=0 and c takes interval values. There one can choose a point outside the finite exceptional set, where full rank forces b²=0, contradiction. Thus **nonconstant shape ratio/translation is impossible in each of these three specific families**, even allowing curved transverse space. This conclusion is an exact algebraic obstruction, not a numerical rank threshold. It does NOT settle arbitrary fixed exceptional shapes, a general translated nonround indicatrix, three or more independent shape coefficients, or arbitrary varying shape.

For the shifted profile one can also see the constraints at the axes without a rank test. Write m=A0^(1/2) m0(zeta-c), h=A0'/(2 A0), |c|<1. The two axial screen lengths are proportional to A0^(-1/2)|c±1|^(-1/2), with unit longitudinal speeds c±1. Their equality of Ricci traces forces
    c''=4c(h²-h'),
    lambda=2[(1-c²)(h'-h²)-(c')²/4].
These are necessary only; the interior angular equations are essential.

Independent coordinate verification: construct the primal L explicitly as a degree-four Taylor jet by the implicit ray equation in section 1, using the local transverse constant-curvature metric gamma_AB=(1+K|x_perp|²/4)^(-2) delta_AB. Compute g, solve the full canonical equation
    g_ij G^j=(y^k partial_k barpartial_i L-partial_i L)/2,
and calculate the coordinate trace of spray curvature at the jet center. Compare against (1). Exact equality was obtained for an even profile with K=1, zeta=3/5 and an odd profile with K=0, zeta=-2/5, with independent rational first and second base derivatives. Approximate Ric values printed were 1.1811230017995005 and 0.10980835809734062. The optimized local calculation passed after an initial direct expansion timed out. These are test norms, not Einstein metrics.

## 5. Genuine progress on the compatibility problem: a third-order jet

Return to the reversible planar case K=0 and the dual compact coordinate z=q/sqrt(1+q²), which is DIFFERENT from the moving coordinate zeta=k_q except on the Euclidean initial slice. Let
    k(t,q)=sqrt(1+q²) A(t,z),
    A(0,z)=1, A_t(0,z)=u(z), A_tt(0,z)=H(z), A_ttt(0,z)=J(z).
Use R=-Ric on unit vectors. In PLANAR-INTEGRAL-EVOLUTION we derived
    R(0,z)=T H+Q(u),
    T H=z H'-z²(1-z²) H''/2-(1+z²)H,
where primes hold t fixed and mean z derivatives. The exact Q is
    3 z²(1-z²)²(u'')²/4+z(1-z²)² u u'''
    +(2z^4-3z²/2-1/2)u u''+(1+z^4/2)(u')²
    -(2z³+z)u u'+3(z³-z)u'u''/2+2u².

For an even polynomial g define c_j(g) as its z^j coefficient and
    FP(g)=sum_(j even) c_j(g)/(j-1).
This is the finite part of the integral of g/z² from 0 to 1. For an even analytic solution of T H+g=-lambda to be full-slit, the two necessary compatibility conditions are
    lambda=c_2(g)-c_0(g)=FP(g).
For polynomials the conditions are sufficient with an even polynomial H: T z^j=-(j-1)(j-2)z^j/2+(j(j-1)/2-1) z^(j+2). Solve downwards from the highest power; set the free z² kernel coefficient to zero, use the constant term to determine H(0), and the two conditions remove the remaining two residual coefficients. This is a finite rational recursion.

Earlier u=1+(147/11) z^4 made these two conditions hold at t=0 but failed at the next derivative. Now choose an initial velocity polynomial with an extra free coefficient:
    C(d)=105105-12012 d,
    A0(d)=7865+22100 d+18340 d²,
    u=A0(d)+C(d) z^4+d C(d) z^6.
This unnormalized choice clears denominators. The two conditions at t=0 hold identically in d, with
    lambda0=-40(3668 d²+4420 d+1573)(4585 d²+32552 d-234520).

Solve T H=-lambda0-Q(u) by the polynomial recursion. At t=0 the differentiated equation is
    R_t=T J+g1,
where g1 is computed with J=0, and the same two compatibility conditions determine lambda1. Exact polynomial arithmetic gives
    FP(g1)-[c_2(g1)-c_0(g1)] = 6006(4d-35) P(d)/1615,
where
    P(d)=109919918342640 d^5+109095358224656 d^4
        +34177820144936 d^3+577768609387320 d²
        +677342856285095 d+235973916288825.

At d=35/4 the shape is quadratic (C=0), so discard that root. P has a real root d* in (-1.652,-1.651), by the exact opposite signs at those rational endpoints; numerical value -1.65181298824220. At this root
    lambda1=-270270(4d-35)(3668 d²+4420 d+1573)
                   (458500 d³+204040 d²-439491 d+1742455).
The gcd of P with each of the lambda0 and lambda1 polynomials is one, so both coefficients are nonzero at this root. Solve T J=-lambda1-g1 with the same polynomial recursion, now over the algebraic coefficient field (equivalently reduce all coefficients modulo P). In the executed calculation J has degree 18 in z. All these identities are exact.

Divide u,H,J by C,C²,C³ respectively to normalize the z^4 coefficient of u to one. The resulting data have
    u≈0.171276151176009+z^4-1.65181298824220 z^6,
    lambda0≈3.02429968124483,
    lambda1≈23.6551683538527.
They specify a smooth real analytic strongly convex dual norm
    F*(t,p)=|p| [1+t u(p_t/|p|)+t² H(p_t/|p|)/2+t³ J(p_t/|p|)/6],
where here u,H,J denote the normalized polynomials. Compactness of the covector unit sphere and Euclidean initial value give full-slit strong convexity on a common small base interval. The Ricci equation holds exactly at t=0 and after one base derivative, in every velocity direction:
    Ric/L = lambda0+lambda1 t+O(t²).
The remainder is uniform in compact angular coordinates. This is only an admissible third-order base jet, NOT an Einstein metric on the neighborhood. In particular a nonzero derivative of the direction-independent part at one slice does not establish a Ricci--Schur counterexample.

## 6. The fourth-order compatibility condition fails

For the specific third-order jet above, compute the coefficient g2 of t² in R with A_tttt=0. The unknown fourth derivative would contribute T A_tttt/2 to this coefficient. Hence its necessary compatibility condition is
    FP(g2)-[c_2(g2)-c_0(g2)]=0.
Reducing this rational polynomial modulo P gives a degree-four remainder whose gcd with P is 1. The exact remainder is large; it is printed by the reproduction script, rather than reproduced here. Therefore no real root of P can extend this particular gauge-fixed third-order jet to fourth order. The free z² coefficient in H or J does not cure the obstruction: a longitudinal coordinate reparametrization t -> t+alpha t³/6+beta t^4/24 changes these kernel coefficients successively without changing the initial u or the coefficients lambda0, lambda1 and lambda''(0) (first derivative one, second derivative zero). A hypothetical extension could be reparametrized to H2=J2=0 before applying the test.

For reproduction the curvature jet calculation uses the Euclidean compact z variable, d0=1-z²,
    P0=z A+d0 A_z, B0=A-z A_z+d0 A_zz, M0=A-z A_z,
    W=P0 partial_t-d0 A_t partial_z,
    b1=P0/sqrt(d0 A B0), b2=sqrt(A/(d0 M0)).
To avoid formal division by P0 in intermediate logarithms, set
    l1=-W(log A+log B0)/2-z A_t,
    l2=W(log A-log M0)/2-z A_t.
Then
    R=(W²P0+2 (W P0) l1)/P0+W(l1+l2)+l1²+l2².
The quotient is exact order by order in t; its numerator is divisible by P0 because it is the smooth curvature contribution. The script explicitly checks divisibility by z at each coefficient, rather than assuming it. In development the polynomial T inverse initially tried to divide by the z² kernel coefficient, which is zero; the corrected recursion stops at power 6 and uses the compatibility identities to remove the final residual. The earlier failed jet and its two incompatible lambda1 predictions are reproduced exactly before the new calculation.

## 7. Assessment

The compact primal indicatrix formulation is simpler for full-slit angular regularity: M is one function on a closed interval and the curvature equation has no spurious axis or turning denominators. It also shows precisely where a base-time evolution is still constrained. At the Euclidean slice the linear operator T on the acceleration degenerates at the turning direction; one scalar lambda cannot absorb both compatibility conditions automatically. Removing a formal division by the turning velocity in the curvature formula does NOT remove the compatibility obstruction to solving for the next base derivative.

The new third-order jet shows that the first compatibility condition and its first base derivative can both be satisfied with a genuinely nonzero lambda'. It is more progress than the earlier second-order jet, but the explicit next-order failure means we still have no exact evolving Einstein solution. Repeatedly fitting finitely many jets cannot prove convergence. A productive next step would be a constraint-preserving evolution with additional geometric freedom (e.g. anisotropic transverse angular dependence or more than one varying base coordinate), or a proof that the constraints propagate for a special class. Merely adding higher polynomial terms at one initial slice is not yet a simple existence proof.

No independent expert review. All rank tests, the coordinate checks, the algebraic root/sign/gcd checks, and the fourth-order obstruction calculation were executed locally using exact arithmetic (decimal root values are illustrative). The existing spherical scalar-majorant construction remains the proven candidate; no changes were made to its manuscript.
