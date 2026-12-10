# Accelerating FLRW-like PW solutions with time-dependent cosmological coefficient

10 December 2026. Author asks for a cosmologically symmetric solution of the PW equation with varying cosmological coefficient, not necessarily Einstein. We use the four-dimensional convention of Heefer–Villaseñor–Fuster arXiv:2606.07121v1 eqs (2),(11),(12): 6 Ric - L(g^{ij} Ric_{ij}+2 Pcal)+2 Lambda L=0, Ric_ij=vertical Hessian Ric, Pcal=g^{ij}(vertical_j(nabla P_i)+nabla^B_delta_j P_i). Lambda is allowed to be a prescribed base function in this equation; no assertion that it is the standard constant-coupling PW action, that a spacetime-diffeomorphism Noether identity is satisfied for an external coupling, or that a consistent dynamical field for Lambda is included. This Lambda is distinct from the Einstein coefficient. The source 2025 Finsler-Friedmann paper arXiv:2504.08062v2 HTML eq (16) gives the separated conformal-time structure (different curvature/sign conventions); it discusses zero-cosmological-term accelerated expansion. The old LeanProject research notes and radial audit supply the PW convention and k=1 formulas.

## 1. Separated equation

On I x R³, use conformal time t<0, y^0=a>0, q=|w|²/a², L=e^(2sigma(t)) a² p(q), p(0)=-1,p'(0)=1. Let sigma''=k (sigma')², 0<k<1, and Lambda_PW=C (sigma')² e^(-2sigma), C real. Write d=p', e=p'', D=pd+2qpe-qd². Canonical spray G^0=sigma' a² U, G^i=sigma' a w^i V, with U=1-p(d+2qe)/(2D), V=1-pqe/D. Tdiv=2U-2qU'+3V+2qV', Nbar=[[2U-2qU',2sqrt(q)U'],[sqrt(q)(V-2qV'), V+2qV']]. Then
 Ric=a² (sigma')² R,
 R=k(2U-Tdiv)+2U Tdiv+4q(V-U)Tdiv'-tr(Nbar²)-2V².
The mean Cartan radial coefficient is tau1=e/d+D'/(2D); mean Landsberg P_i=sigma' cov(m) with cov(m)=(-2qm,2sqrt(q)m) in the time/radial plane at a=1; m=4q(U-V)tau1'+[4U-3V+2q(U'-V')]tau1. The dynamical derivative is nabla P_i=a (sigma')² cov(n), n=k m+4q(U-V)m'+[2U-3V+2q(U'-V')]m.

The radial inverse fundamental tensor with scale removed is gbar_inv=[[d+2qe,2q^(3/2)e],[2q^(3/2)e,p-qd+2q²e]]/D, transverse inverse 1/d. For a two-homogeneous scalar a² h(q) the plane Hessian hess2(h)=[[2h-2qh'+4q²h'',-4q^(3/2)h''],[-4q^(3/2)h'',2h'+4qh'']]. Put jac(h,j)=[j cov(h)-2q cov(h)',2sqrt(q)cov(h)'] (two columns). Then vertical Ricci trace Hric=tr(gbar_inv hess2(R))+4R'/d. For Pcal=(sigma')² e^(-2sigma) Pc, the radial contraction is
 Pc=tr(gbar_inv [jac(n,1)+k cov(m)(1,0)-jac(m,0)Nbar-hess2(U) cov(m)_0-hess2(sqrt(q)V)cov(m)_1])
     +2[2n-2mV-2U'cov(m)_0-2sqrt(q)V'cov(m)_1]/d.
This follows from the previous k=1 direct-coordinate contraction: each base derivative of a sigma'-linear spray or Landsberg term replaces sigma''/(sigma')²=1 by k (in R, n, and the horizontal base derivative of P); vertical terms unchanged. More explicitly, the two terms in Pc arise from vertical derivative of nabla P and Berwald-horizontal derivative of P, including -N partial_y P and -partial_y N times P. Audit below checks the generalized radial formula algebraically, not a fresh full 4D coordinate audit for arbitrary k.

Thus the exact equation reduces to E=6R-p(Hric+2Pc-2C)=0. Its highest p^(6) coefficient, verified symbolically, is -16 q^4 p^5 (p')²/D^4, independent of k,C. At p=q-1 the residual is -2[(3k-C)q+C+3k-6], so the only normalized quadratic solution is k=1,C=3. In particular analytic regular ODE existence on angular bands is immediate.

## 2. Analytic existence including the comoving axis

Set p=-1+q h(q), theta=q d/dq. In Euler jets of h, d=(1+theta)h, qe=theta(1+theta)h and D is analytic, D=-1 at (q,h,theta h,...)= (0,1,0,...). U,V,R are analytic in q and Euler jets (the radial off-diagonal entries of Nbar scale as q^(-1/2),q^(1/2), so their trace products are analytic); tau1,m,n are q^-1 times analytic functions. In gbar_inv the diagonal entries are analytic and off-diagonal is sqrt(q) times analytic. In hess2(R), the 00,01,11 entries are respectively O(1), q^(-1/2), q^-1 times analytic Euler expressions. In Pc, cov(m) has weights (1,q^-1/2), jac(n,1), jac(m,0)Nbar, and both Hessian products have diagonal weights at worst (1,q^-1) and off-diagonals q^-1/2 (the base derivative term is no worse). Transverse terms are at worst q^-1. Hence q E is analytic in (q,h,theta h,...,theta^6 h); its value at the equilibrium is zero and coefficient of theta^6 h is +16, from highest derivative coefficient and q^5 p^(6)= (theta+1)theta(theta-1)...(theta-4)h. Analytic implicit function theorem gives an Euler first-order system theta Y=F(q,Y), Y=(h,theta h,...,theta^5 h).

The exact linearization on delta p=q^j has leading coefficient in q^(j-2) equal to
 I(j)=2 j(j-1)(2j-1)(2j+1)[2j²-(k+3)j+2k].
Verified by symbolic chain-rule linearization about p=q-1, including all k-dependent terms. At k=1 this is the earlier endpoint polynomial. The indicial polynomial for the Euler system is I(l+1). For integer j>=2 and 0<k<1 the square bracket is strictly positive (j=2 gives 2; j>=3 use 2j²-4j>=6); thus no positive integer l is a resonance. Analytic Briot–Bouquet theorem gives a unique convergent analytic h near 0 with h(0)=1 and other Euler jets zero. Lorentzian signature follows from p=-1,p'=1,D=-1 at the axis and continuity. This proves an exact, axis-inclusive conic PW solution for every 0<k<1 and C. Not a formal series or numerical shooting claim.

The first coefficient is p=-1+q+b q²+..., E(0)=2(-C+60b-3k+6), so b=(C+3k-6)/60. Choose C=6-3k>0 to eliminate the quartic correction. The next coefficient is c=(k-1)/[35(9-k)] from I(3)=420(9-k) and quadratic residual 12(1-k)q. Higher nonlinear terms do not contribute to this order since delta h starts at q² and qE is analytic. Therefore
 p=-1+q-(1-k)/(35(9-k)) q³+O(q⁴).
In particular p nonquadratic. Ric/(a² sigma'^2)-3k p=2(1-k)q+O(q²) (since p''(0)=0), so this family is not Einstein. Nonquadratic spray follows, for example, from V=1-6c q²+O(q³). At k=1,C=3 analytic uniqueness recovers quadratic de Sitter. Analytic regular-singular dependence on parameter k near 1 can also be proved via the coefficient majorant theorem or standard parameter version; not needed here, and no uniform cone/deviation estimate as k approaches 1 claimed.

## 3. Proper cosmological time

Take sigma=-(1/k)log(-t) in dimensionless units. Proper time T=k/(1-k) (-t)^(-(1-k)/k), scale A=e^sigma=[(1-k)T/k]^(1/(1-k)), H=A'/A=1/[(1-k)T]. In proper time L=(y^T)^2 p(A²|w|²/(y^T)^2). Comoving curves geodesic, and their osculating metric is -dT²+A² dx². Lambda_PW=C H². For k=1/2,C=9/2, A=T²,
 Lambda_PW=18/T²,
 p=-1+q-q³/595+O(q⁴).
This is an exact analytic local solution with acceleration, a positive decreasing PW coefficient, and a sixth-order leading velocity correction. Fundamental tensor difference in an FLRW orthonormal frame is O(q²) (radial leading term -15 q²/595, transverse -3 q²/595, time-space O(q^(5/2))). The Ricci ratio on the comoving axis is 6/T², not the PW coefficient and not an Einstein coefficient off axis.

## 4. Status

Actually executed SymPy audit: p^(6) coefficient, quadratic residual, indicial polynomial, axis constant term, and tuned first nonquadratic coefficient, all reproduced. See research/scripts/pw_variable_lambda_flrw_audit.py. One initial assertion using structurally unequal but algebraically identical SymPy expressions was corrected to an expand-to-zero test; rerun passed. The analytic existence proof uses the earlier radial PW identities and a regular-singular argument, not Lean. No numerical continuation or causal cone extension, physical field equation for Lambda, or simultaneous variable-Einstein/PW solution established. No literature priority claim. Keep the distinction between modified PW equation with external base-dependent coefficient and ordinary PW with fixed cosmological constant. Next: derive independent 4D coordinate check for general k; explore whether full action admits variable coupling; investigate simultaneous Einstein/PW and arbitrary scale factors.
