# A failed elementary construction in angular momentum coordinates

12 December 2026. This is separate from the [convergent counterexample](../manuscripts/ricci-schur-majorant.tex).

**Restricted result.** Consider a reversible rotationally invariant regular analytic metric on an interval times the unit round two-sphere. Write its unit co-sphere as
```
p_t = ± E(t,p),    p = |angular covector|,    E² = H(t,q),    q=p².
```
If H is rational in q with analytic radial coefficients, the Einstein coefficient is constant. This allows implicit algebraic velocity laws outside the earlier rational-velocity search. It concerns a graph on the co-sphere, a different condition from rationality of the homogeneous dual norm.

Indeed rotational invariance and reversibility give both reflections in a meridian. The meridian is a strictly convex oval with positive curvature. To see the dual assertion directly, the gradient of half the squared norm takes the unit oval to its supporting covectors, with invertible differential equal to the fundamental tensor. Its inverse has positive definite differential as well. At the maximum angular momentum the radial covector vanishes and the angular momentum has a nondegenerate maximum as a function of the radial covector. Thus H has a **simple positive zero** at the turning point and H(t,0)>0. This is where full regularity matters.

## Formula

On the outgoing half put z=|angular velocity|/y^t, F=y^t f(t,z). In this paragraph f is a norm profile. Along the co-sphere use
```
p=f_z,   E=f-pz,   z=-E_p,   f=E+pz,   U=z_p,   V=z/p.
```
Primes below hold p fixed. Set h_b=(log(f/b))'/2. Then
```
lambda f² = q V² + sum over b=U,V of ( -h_b' - h_b² + h_b f'/f ).       (1)
```
For a derivation, the angular Euler equation for length makes the angular momentum covector parallel for the round connection, hence p constant. Speed F is constant in affine parametrization. The radial half-spray is (y^t)² A and the angular one is the round half-spray plus y^t y^i B, where A=f'/(2f), B=A-z'/(2z). Evaluate in angular normal coordinates. The derivatives of the round half-spray contribute the round Ricci term z² after division by (y^t)². All first base derivatives of the angular metric vanish there. With subscripts z denoting U^{-1} partial_p and T denoting partial_t at fixed z, the remaining trace is
```
J=2A-z A_z+2B+z B_z,
2A_T-J_T+2AJ+2z(B-A)J_z
 -(2A-z A_z)²-2z A_z(B-z B_z)-(B+z B_z)²-B².
```
Here J=2A+h_U+h_V, B=h_V and B+z B_z=h_U+z A_z (differentiate zB=zA-z'/2). Substitution gives (1) using partial_T=partial_t-z' partial_z. The [symbolic check](scripts/schur_dual_check.py) verifies the arbitrary-jet identity independently.

## Pole argument

Suppose lambda and its derivative are nonzero on an interval. Work on a smaller generic interval with degrees and multiplicities fixed, using square-free factorization over meromorphic radial germs and avoiding the isolated exceptional parameters of discriminants and leading coefficients. All identities in (1) are rational in q since
```
f=(H-q H_q)/sqrt(H),   V=-H_q/sqrt(H),   U=V+2q V_q.
```
The physical open half suffices for rational continuation. No complex positivity is assumed.

* At infinity a leading power H ~ c q^d with d>1 gives f² of degree d, qV² of degree d-1 and bounded radial logarithmic terms. Impossible.
* At a finite pole P of H of order d≥1 put x=q-P. Here P is nonzero, f² has pole order d+2 and each radial logarithmic expression has order at most two. Hence lambda=1/P by (1), since
```
qV²/f² = q (H_q/(H-qH_q))² = 1/P - (1+2/d)x/P² + O(x²).
```
For d≥2 the linear term also has to vanish, which is impossible. Thus at most one pole occurs, simple, and it must move.
* In the pole case write H=a+bq+c/(q-P), c nonzero. Its numerator has degree at most two and has the simple physical zero, hence has no repeated zero. The roots of
```
N=(q-P)²(H-qH_q)=a(q-P)²+c(2q-P)
```
therefore avoid H=0, q=0 and q=P. At a root Q of multiplicity m of N, the orders of f,V,U are m,0,m-1 respectively (use f_p=pU). If Q moves, the coefficient of (Q')²/(q-Q)² on the right of (1) is
```
sum over k=0,m-1 of ((m-k)/2+(m²-k²)/4) = (m²+4m+1)/4 > 0.
```
The left side is regular. All roots must be stationary. If a=0 this fixes P/2. Otherwise the product of the roots equals P times half their sum and is nonzero. Again P is constant, a contradiction.
* Without poles H is affine. The co-sphere is an ellipsoid, hence the metric is Riemannian. Explicitly in radial arclength write the metric as dt²+A² dΩ². Its radial and tangential Ricci eigenvalues are -2A''/A and (1-A'²-AA'')/A² by the warped metric Christoffel symbols Γ^t_ij=-AA'Ω_ij and Γ^i_tj=A'/A δ^i_j. Equality gives AA''=A'²-1 and differentiation gives (A''/A)'=0.

This rules out for instance H=(1-q/a(t))/(1+b(t)q), including cancellation cases when regular. The method does not decide the general algebraic problem, and it does not address metrics without spherical symmetry.
