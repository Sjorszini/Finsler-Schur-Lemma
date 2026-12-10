# Accelerating isotropic Ricci–Schur cosmologies and the regular-light-cone obstruction

10 December 2026. Author asks whether the conic counterexample can give a time-dependent cosmological coefficient in a physically realistic geometry, using Ric_L=lambda L, not PW. We obtain a local analytic, spatially homogeneous and isotropic Lorentzian conic family including comoving observers, with accelerated power-law expansion and positive lambda decreasing as inverse proper time squared. It is not a viable full cosmology: the regular null-jet theorem forbids a smooth nondegenerate light cone in this symmetry class for nonconstant lambda. No photon propagation, matter equations, or observational fit established.

## 1. Flat cosmological symmetry and exact Einstein reduction

On I x R³, use conformal time t<0, a=y^t>0, z=|w|/a, q=z², and L=e^(2sigma(t)) a² p(q), p(0)=-1, p_q(0)=1. Thus the fundamental tensor on the comoving axis is e^(2sigma) diag(-1,1,1,1), and it remains Lorentzian in a sufficiently narrow open timelike cone by continuity. The cosmological principle implies this kind of homogeneous velocity profile (Hohmann–Pfeifer–Voicu, Cosmological Finsler Spacetimes, arXiv:2003.02299). Here we use a time-independent profile, not the most general isotropic ansatz.

Use the earlier rotational spray and Ricci formula (FINSler-RICCI-SCHUR-CONIC-COUNTEREXAMPLES.md, FINSler-RICCI-SCHUR-FULL-SLIT.md). Put d=p_q, D=pd+2q p p_qq-q d², U=1-p(d+2q p_qq)/(2D), J=pd/(2D). The canonical spray is G^t=sigma' a² U, G^i=sigma' a w^i (U+J). Then Ric_L=a²[(sigma')² R+sigma'' S], with primes on U,J meaning q derivatives:
 R=3(U²+4q J U')+2q J(6J'+4q J'')-(J+2q J')²+4J(J+2q J')-6J²,
 S=-3U-3J-2q J'.
The expression is the n=4 radial R,S of the earlier notes after H=z J. At q=0, U=J=1/2, R=0, S=-3; hence lambda=3 sigma'' e^(-2sigma).

Choose a constant k with 0<k<1 and sigma=-(1/k) log(-t), so sigma''=k (sigma')². The full Einstein equation is precisely
 E[p]=R+k(S-3p)=0.
This is an exact angular equation; no PW imposed.

## 2. Analytic local existence including the axis

Write p=-1+q h(q), h(0)=1, theta=q d/dq. Then p_q=(1+theta)h, q p_qq=theta(1+theta)h. At equilibrium (q,h,theta h,...)= (0,1,0,...), D=-1. U,J are analytic in q and h's Euler jets through order two; R,S are analytic in Euler jets through order four, since q J'=theta J and q² J''=theta(theta-1)J. Linearize the Euler equation at q=0, h=1: on perturbation delta h=q^l the leading coefficient is
 I(l)=l(l+1)(2l+3)(k-2l+1).
Indeed at q=0 (i.e. discard explicit q terms), U=1/2, J=d/[2(d+2theta d)], so delta U=0, delta J=-l(l+1)delta h; delta R=(2l+3)(2l-1)delta J, delta S=-(2l+3)delta J. This gives I(l). Its leading coefficient is -4, nonzero. The analytic implicit function theorem solves for theta^4 h, yielding a first-order analytic regular-singular system in (h,theta h,theta² h,theta³ h). Its linearized eigenvalues are -1,0,-3/2,(k+1)/2. No positive integer occurs for 0<k<1. By the classical analytic Briot–Bouquet theorem there exists a unique analytic local profile with the specified equilibrium. This is a genuine convergent local solution, not a truncated Taylor solution. Reference for analytic system theorem: arXiv:1307.3823, Proposition 2.1 (also used in earlier PW endpoint analysis).

Exact coefficients from direct SymPy series computation:
 p=-1+q+q²/5 + [3(21k-62)/(350(k-3))] q³ + [(3185k²-25209k+46269)/(15750(k-5)(k-3))] q⁴ + O(q⁵).
For k=1/2: p=-1+q+q²/5+(309/1750)q³+(137843/708750)q⁴+O(q⁵).
The nonzero q² term proves nonquadraticity, and the nonzero lambda then rules out Berwald. The entire base t<0, x in R³ has a common small cone q<epsilon around the comoving axis. No numerical continuation or existence at a finite null root was attempted.

## 3. Cosmological interpretation and limits

Along comoving observers, proper time T= k/(1-k) (-t)^(-(1-k)/k) ranges (0,infinity). The comoving curves are geodesics: the spatial spray vanishes on the axis and the time equation is the ordinary lapse reparametrization. The osculating metric along the normalized comoving field is -dT²+A(T)² dx², where A=e^sigma=[(1-k)T/k]^(1/(1-k)). This is the scale of the comoving fundamental tensor, not a radar measurement or a redshift fit. A''(T)>0, and H=1/[(1-k)T]. The Einstein coefficient is
 lambda(T)=3k/[(1-k)² T²]=3k H².
For k=1/2, T=-1/t, A=T², lambda=6/T². For k approaching 1 from below the power becomes large; the normalized shape remains nonquadratic with p_qq(0)=2/5, so no near-Riemannian angular claim. The ansatz makes no standard GR assertion about stress-energy conservation, nor identifies lambda with a measured dark-energy density without a dynamical framework.

## 4. General isotropic no-go for regular null cones in dimension four

This applies even to the most general smooth time-dependent profile L=a² P(t,q) on I x a constant-curvature spatial 3-manifold (q=gamma(w,w)/a²). Assume a smooth accessible future null cone q=q_*(t)>0 and nondegenerate Lorentzian fundamental tensor there. P(t,q_*)=0 and P_q(t,q_*) !=0 by nondegeneracy: otherwise the entire vertical derivative of L vanishes at a nonzero null vector, contradicting g_L y !=0. The implicit function theorem gives smooth q_*. Taylor factorization yields
 Q=P_q(t,q_*) [gamma(w,w)-q_* a²],
 L=Q+Q² psi
for a smooth (-2)-homogeneous psi near the null cone. Q is a regular Lorentzian quadratic Lagrangian (same signature as L by the null rank-one Hessian update). Apply FINSler-RICCI-SCHUR-NULL-JET-RIGIDITY.md: in dimension four Ric_L-Ric_Q=O(Q²). Null Einstein equation implies Ric_Q=mu Q by quadratic null-cone rigidity, and the contracted Bianchi identity makes mu constant. Divide by Q and take the null limit to obtain lambda=mu, hence d lambda=0. This rules out a regular isotropic Lorentz-Finsler spacetime with nonconstant Einstein coefficient, assuming the earlier null-jet identity (its proof is in that note). It does not exclude singular null cones, anisotropic structures with genuinely anisotropic first null jets, or an approximate cosmological principle. An ordinary coordinate interchange does not change the causal character of the lambda gradient; a signature modification is a different metric and needs its own curvature check.

## 5. Status and next steps

Actual SymPy calculation ran for R,S and E Taylor coefficients up to q³, using the earlier exact radial formula; script retained as research/scripts/einstein_cosmological_axis_audit.py. Analytic existence and isotropic no-go are mathematical deductions, not Lean verified. Literature search identified arXiv:2003.02299 (cosmological symmetry), arXiv:2306.00722 (cosmological unicorn) and the 2025 Finsler-Friedmann work; those address distinct gravitational equations or geometry. No priority claim or data fit. Next: examine direction-dependent null first jets with controlled anisotropy, or singular-cone models only after establishing physically usable null dynamics. Do not equate the local axis solution with a cosmologically viable spacetime.
