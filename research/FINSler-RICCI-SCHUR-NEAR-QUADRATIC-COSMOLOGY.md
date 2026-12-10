# Near-quadratic Einstein cosmologies with varying Einstein coefficient

10 December 2026. Follow-up to FINSler-RICCI-SCHUR-COSMOLOGY.md. Author asks for approximate quadraticity, dropping light-cone smoothness requirements. New exact near-quadratic existence on every compact timelike angular band separated from axis and null, and exact necessary axis equation for genuinely time-dependent profiles. Numerical illustrations and symbolic identities actually executed. No PW imposed.

## 1. Existing axis-inclusive family

For proper time T and A(T)=T^m, m>1, previous analytic profile gives L=dot T² p(u²), u=A(T)|dot x|/dot T, p(q)=-1+q+q²/5+O(q³). Ric_L=lambda L with lambda=3m(m-1)/T². The fundamental tensor is precisely quadratic on comoving directions. In a background orthonormal time/spatial frame, its difference from diag(-1,1,1,1) has time entry 3q²/5+O(q³), radial/time mixed entry -4q^(3/2)/5+O(q^(5/2)), radial spatial entry 6q/5+O(q²), and transverse spatial entries 2q/5+O(q²). Thus the Euclidean operator norm of the component difference is 6q/5+O(q²). This is closeness on a shrinking slow-velocity cone, not arbitrary C^4 closeness on a fixed axis-inclusive cone.

## 2. Arbitrarily near-quadratic on fixed angular bands

Use earlier exact angular equation E=R+k(S-3p)=0 for L=(-t)^(-2/k) a² p(q), t<0, q=|w|²/a², 0<k<1. Definitions and Ricci formula are in COSMOLOGY.md. At p=q-1 the residual is 2(1-k)q, so k=1 gives de Sitter. The coefficient of p'''' in E is -4 q³ p³ (p')²/D³, where D=p p'+2q p p''-q(p')². At p=q-1, D=-1 and this coefficient is nonzero throughout 0<q<1. Fix any compact interval [q_-,q_+] in (0,1) and q0 in its interior. Impose p(q0)=q0-1, p'(q0)=1, p''(q0)=p'''(q0)=0. Standard analytic ODE normal form and continuous dependence along the compact quadratic solution imply a common open neighborhood of the interval on which the perturbed profiles exist for all k sufficiently close to 1, and converge to q-1 in C^r for every finite r (differentiate the ODE). By continuity p<0, p'>0, D<0 there, hence fundamental tensor Lorentzian and velocities timelike. This proves an exact Einstein family arbitrarily close in fundamental tensor and all finite derivative norms to its quadratic FLRW comparison on any fixed compact interior angular band, and locally in base time to de Sitter after a common normalization. No numerical existence assumption. The band itself excludes the axis and is not convex; one can restrict to smaller convex subcones, at cost of domain isotropy. No extension through axis or null asserted.

Proper-time scale A and H satisfy dH/dT=-(1-k)H²; lambda=3kH², d lambda/dT=-2(1-k)H lambda. Normalize H at a common reference epoch if comparing different k. Relative variation per e-fold is d log lambda/d log A=-2(1-k), tending to zero as k tends to 1. No claim of fixed nonzero variation rate in the limit.

Actual SciPy RK45 integration (solve_ivp default RK45, rtol=1e-10, atol=1e-12, max_step=.01) from q0=.4 to .1 and .7, sampled 601 points each way. k=.99, .999, .9999 gives max Euclidean operator norm of normalized fundamental tensor difference .0161014010, .00160696474, .000160664750, respectively. Max profile differences .000126192985, .0000125790383, .00000125750300. p' minima .9973802588,.9997392515,.9999739373. D negative at sampled points. k=1 reproduced quadratic to floating roundoff. No interval-certified numerical bound. Exact symbolic coefficient and quadratic residual verified independently in same script.

## 3. Fixed-shape axis obstruction and possible way around it

For p=-1+q+b q²+O(q³), coefficient of q in E is 2(k-1)(5b-1), verified symbolically. Thus for k!=1 the normalized b=1/5 cannot be made small by taking k close to 1 if axis regularity and time-independent shape are required. The exact band theorem is not a fixed-cone axis-inclusive theorem.

Allow genuine time dependence of the shape, with cosmic proper time T and L=a² P(T,q), q=|w|²/a², P=-1+C(T)q+f(T)C(T)² q²+O(q³), C=A². Put H=C'/(2C). Write G^0=a² U, G^i=a w^i V; from the canonical Euler–Lagrange formula with d=P_q,e=P_qq,D=P d+2q P e-q d²,
 U=[(d+2qe)(P_T-2q d_T)+4q² e d_T]/(4D),
 V=[2qe(P_T-2q d_T)+2(P-qd+2q²e)d_T]/(4D).
Direct expansion gives U=q C'/4+O(q²), V=H+q[(f C²)'/C-3 f C']+O(q²) = H+C q(f'-2H f)+O(q²). The exact Ricci formula is
 R=2 U_T-Tdiv_T+2U Tdiv+4q(V-U)Tdiv_q-(2U-2q U_q)²-4q U_q(V-2q V_q)-(V+2q V_q)²-2V²,
 Tdiv=2U-2q U_q+3V+2q V_q,
 Ric=a² R.
The axis Einstein equation gives lambda=3(H'+H²). The next coefficient of R-lambda P, divided by C, equals -5 f''+10H f'+(10 f-2)H'. Hence a necessary condition is
 (f'-2H f)'=-(2/5)H',
 or f'-2H f=-(2/5)H+constant.
For H close to a constant on a finite time interval, choose the integration constant to cancel that reference value, and small initial f. The linear first-order ODE then allows arbitrarily small f on the interval. This demonstrates that the fixed-shape quartic obstruction does not persist at the first nontrivial order for variable shapes. It is not a proof of convergence or existence of a full profile. Higher coefficients and analytic PDE existence remain to be established. This is the natural next target for a fixed-cone near-quadratic cosmology including comoving observers.

## 4. Verification status

Actually executed symbolic fourth-order coefficient, quadratic residual, fixed-shape axis coefficient and arbitrary-time-dependent axis Ricci identities. Numerically integrated exact angular equation at three nonzero deviations plus k=1. Script below reproduces calculations. No Lean check, PW condition, observational fit, or new extension to null/axis of the band solutions.
