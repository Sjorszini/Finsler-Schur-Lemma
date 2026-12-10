# Broad-cone PW cosmology: linearized obstruction, numerical continuation, and regular-null rigidity

10 December 2026. Follow-up to the tuned variable-Lambda PW family and cubic expansion. Three new results: numerical continuation up to q=.95; a factored principal symbol for the genuinely time-dependent linearized PW equation and a distributional obstruction to a purely linear high-frequency mechanism; a regular-null necessary condition and quantitative nonquadraticity bound for arbitrary time-dependent isotropic PW metrics. The last result is nonlinear and does not assume control of time derivatives. No exact singular-boundary high-frequency nonlinear family has been obtained.

Conventions: 6 Ric - L(g^{ij} Ric_ij+2 Pcal)+2 Lambda L=0, Ric_ij=vertical Hessian Ric. Lambda may be a prescribed base function; not a claim about a consistent variable-coupling action.

## 1. Broad compact timelike cones: exact existence near de Sitter and numerics

Use FINSler-PW-VARIABLE-LAMBDA-FLRW.md notation, sigma''=k sigma'^2, k=1-1/m, C=6-3k, Lambda=C H^2 in proper time, p(0)=-1, p'(0)=1. The normalized analytic solution at the axis is unique. The regular-singular system for h=(p+1)/q has no positive integer eigenvalues at k=1 or for 0<k<1, with nonzero highest Euler derivative coefficient. The analytic solution depends analytically on k near 1 on a common small disk. One justification: append k-1 as a parameter with zero Euler derivative, use the same coefficient majorant proof of the analytic Briot-Bouquet theorem; the inverse matrices (jI-A(k)) are uniformly O(1/j) for sufficiently large j, and uniformly bounded for the finitely many smaller positive integers on a small parameter neighborhood. The equilibrium is independent of k. Since p_1=q-1, standard normal-form ODE continuous dependence extends this convergence in every finite angular C^r norm to any fixed [0,Q], Q<1: the highest derivative coefficient at reference is 16 q^4(1-q)^5, nonzero on any compact interval avoiding 0 and 1. Nondegeneracy and timelike sign persist by continuity. No uniform assertion at q=1. The normalized variation per expansion e-fold is d log Lambda/d log A=-2/m, tending to zero. This does not realize a fixed appreciable variation in the near-quadratic limit.

Executed numerical integration: exact Fraction Taylor coefficients through degree 13, initialized at q=.08, solved the exact sixth-order radial equation by DOP853 with rtol=3e-10, atol=3e-12, max_step=.02, sampling 500 points per angular interval. Compact k=1 formula from old LeanProject plus R correction (k-1)(2q w'-3V), w=U-V, and Pc correction (k-1)*2(-3d²mq+3dmp+2d m' p q+4e m p q)/(dD). Cross-check for k=.5 and .99 using degree 15, q=.10, rtol=3e-11 reproduced displayed results. k=1,C=3 reproduced the quadratic metric to roundoff. Sampled Euclidean operator norm of the difference from diag(-1,1,1,1) in the FLRW orthonormal frame:
m | q=.25 | q=.5 | q=.75 | q=.9 | q=.95
2 | .0031916281 | .0315664991 | .2745659358 | 1.6844950964 | 4.3356579413
10 | .0006744141 | .0067965686 | .0632715473 | .4710248435 | 1.5547072682
100 | .0000683102 | .0006915742 | .0065509890 | .0515604848 | .1855319431
1000 | .0000068398 | .0000692789 | .0006574234 | .0052048955 | .0189098209
Each maximum sampled over [.08,Q]; no interval-certified bound, no numerical assertion for unsampled [0,.08] (analytic axis expansion applies). All integrations reached .95 with p<0,p'>0,D<0 at sampled points; not continued to actual null boundary. For speed .338 (q=.114244) the relative clock-rate difference sqrt(-p/(1-q))-1 was 1.5996123e-6, 3.3610874e-7, 3.3997853e-8, 3.4037040e-9 respectively. Clock-rate comparison is conditional on the usual Finsler proper-time interpretation and background speed identification, not an actual fit of a Doppler experiment.

## 2. Arbitrary time-dependent linearization

In conformal time t, L=e^(2sigma) a² p(t,q), a=y^t, q=|w_spatial|²/a², h=sigma', C(t)=e^(2sigma)Lambda(t). Let p=q-1+epsilon v(t,q). With primes meaning q derivatives and subscript t conformal time derivative, put U0=h(q+1)/2, V0=h. The linearized spray coefficients (G^0=a² U, G^i=a y^i V) are
 U1=h q²(q-1)v''+h q(1-q)v'/2+h q v/2+q v_t'/2-v_t/4,
 V1=h q(q-1)v''+v_t'/2.
The first variation of the mean Cartan radial coefficient is tau1=q(1-q)v'''+(5-3q)v''/2. Define
 m1=(partial_t+4q(U0-V0)partial_q+4U0-3V0+2q(U0'-V0'))tau1,
 n1=(partial_t+4q(U0-V0)partial_q+2U0-3V0+2q(U0'-V0'))m1.
Use the radial curvature formula of the prior notes, replacing k(2U-Tdiv) with 2U_t-(Tdiv)_t, n with the time-dependent expression above and the horizontal base derivative k cov(m)(1,0) with cov(m_t)(1,0). Differentiate Ricci Hessian contraction and inverse metric as usual. The script constructs the entire linear operator and prints all coefficients. This is a linearization of the radial reduction, not a new independent full four-dimensional coordinate audit.

The unscaled background PW residual is
 E0=2[(C-3h_t)q-C+6h²-3h_t].
At fixed expansion and prescribed C this vanishes for all q iff h_t=h² and C=3h², i.e. flat de Sitter (including Minkowski). The linearized equation is E0+mathcal D v=0 with the appropriate perturbation amplitude absorbed into v. Its sixth-order principal polynomial in formal derivative symbols (xi for t, eta for q) is exactly
 -4q²(q-1)^3 eta^4 [xi+2q(q-1)h eta]^2.
Thus the top derivatives are angular fourth derivatives times two derivatives along the unperturbed geodesic transport direction partial_t+2q(q-1)h partial_q. Pure angular high-frequency modes are noncharacteristic at any interior timelike point with h!=0. A spacetime oscillation may be characteristic if its phase is conserved along the background geodesic transport. This is a degenerately factored symbol, not a proof of well-posedness/hyperbolicity or nonlinear solutions.

Linear no-go (rigorous on any fixed interior open time/angular region): if E0 is not identically zero, no sequence v_n ->0 in distributions (in particular uniformly) can satisfy D v_n=-E0, or D v_n+E0 ->0 in distributions. For a test function phi, <D v_n,phi>=<v_n,D*phi>->0. Therefore a finite smooth cosmological residual cannot be canceled by infinitesimal linear metric corrections even when their sixth derivatives oscillate wildly. For uniformly small v, any compactly supported test phi with nonzero integral against E0 also gives ||v||_infty >= |int E0 phi|/||D*phi||_L1. This only concerns the linearized equation; uncontrolled nonlinear products of higher jets could have a nontrivial weak limit. No nonlinear interior no-go or constructive high-frequency solution established.

Executed SymPy: variations U,V checked against direct canonical spray expression, principal polynomial factorization exact, stationary indicial coefficients for j=2..6 checked against earlier general-k formula. No actual nonlinear time-dependent PDE integration.

## 3. Regular-null rigidity for arbitrary isotropic PW metrics (not necessarily Einstein)

Let L=(y^T)^2 P(T,q), q=A(T)^2|y_spatial|²/(y^T)^2, A>0, normalized at the axis by P(T,0)=-1, P_q(T,0)=1. Assume a smooth accessible null cone q=q_*(T)>0, smooth regular Lorentzian fundamental tensor through null, finite smooth PW curvature/Landsberg contractions and finite Lambda. Nondegeneracy forces s(T)=P_q(T,q_*)!=0, and s>0 if the root is the first outward simple root from P<0. By Taylor expansion
 Q=s(T)(A²|y_spatial|²-q_*(T)(y^T)^2), L=Q+Q² psi,
 with smooth -2 homogeneous psi. The earlier null jet identity (FINSler-RICCI-SCHUR-NULL-JET-RIGIDITY.md) gives Ric_L=Ric_Q on null; alternatively the spray difference is O(Q) with vertical divergence O(Q), giving zero Ricci difference on null. The PW equation evaluated at L=0 gives Ric_L=0, since all other terms have a factor L. Thus Ric_Q vanishes on the whole Q-null cone, implying Ric_Q=mu Q by quadratic algebra, and mu constant by the ordinary contracted Bianchi identity. This is independent of whether L is Einstein or Lambda constant. It uses only the null VALUE identity, not the stronger four-dimensional first Ricci jet theorem.

The quadratic first-null-jet metric is spatially flat FLRW with lapse N=sqrt(s q_*), scale B=A sqrt(s). In its own proper time dS=N dT it must be Einstein, hence
 (1/N) d(log B)/dT = H_null = constant,
 B(T)=B(T0) exp(H_null int_(T0)^T N dt).
This is a necessary null-data condition for all exactly isotropic smooth regular-null PW solutions. It does not force the osculating comoving A itself to be de Sitter unless the null data equal the quadratic ones.

Separated profiles p(q) have constant s and q_*. Then A must be exponential or static; no accelerating power-law m>1 separated solution can have a smooth regular light cone at a finite simple root. Direct symbolic check with p=0,d=p'!=0,D=-q d² gives U=V=1, U'=(d+2qe)/(2qd), V'=e/d, R=2(1-k), so PW residual at root is 12(1-k) irrespective of C or p''. This rules out a smooth regular root for k!=1 even though numerical continuation may approach a singular root.

## 4. Nonlinear quantitative near-quadratic obstruction including null

Fix a compact time interval I and positive A(T). Suppose a sequence of smooth regular-null isotropic PW metrics satisfies the same comoving normalization and approaches the quadratic FLRW fundamental tensor uniformly in an orthonormal background frame over every direction from the axis to its first null boundary (which may move). Write delta for a uniform bound of the Euclidean operator norm of the component difference. The transverse eigenvalues are P_q, so |P_q-1|<=delta throughout [0,q_*]. Integrating from P(T,0)=-1 gives 1/(1+delta)<=q_*<=1/(1-delta) and 1-delta<=s<=1+delta (delta<1). Hence B -> A and N ->1 uniformly as delta->0. The exact null condition above implies H_null=(log B(T1)-log B(T0))/int N, hence H_null remains bounded and converges to the corresponding endpoint slope of log A. Taking the limit in the integrated null relation shows log A is affine in T. Thus no fixed non-de Sitter comoving history can be approached uniformly in the fundamental tensor on the full regular timelike-to-null domain, even if higher vertical/time derivatives become arbitrarily large. This is an exact nonlinear obstruction, not a statement about observational data or singular boundaries. In particular no need to assume C^6 convergence or bound higher jets. It does not exclude a boundary layer with non-negligible metric deviations, a singular null cone, anisotropy, or closeness on a compact timelike subcone.

Illustration: A=T² on [1,2], normalized units. Put e=-log(1-delta)/2, n_-=sqrt((1-delta)/(1+delta)), n_+=1/n_-. Then |log B-log A|<=e, n_-<=N<=n_+. The equal-time three-point second difference D_A=2log A(1.5)-log A(1)-log A(2)=4log(1.5)-2log2=0.2355660713. By the null condition and the preceding estimates,
 D_A <= 4e + (2log2+2e)*(n_+-n_-)/(2n_-)
     = -2log(1-delta)+(2log2-log(1-delta))*delta/(1-delta).
Monotonic RHS and numerical root (SciPy brentq) give delta>=0.06502654746, i.e. at least about 6.50% somewhere on the full causal domain, independently of high derivatives. Bound is conservative and is a bound on normalized tensor components, not direct observational error.

## 5. Status

The broad cone calculations and symbolic checks were actually executed in this session; numerical estimates are not certified. Analytic broad-cone existence near de Sitter uses parameter-dependent regular-singular existence and ordinary continuous dependence; null obstruction uses earlier proven null-value identity and PW at a regular null cone. No Lean verification, action for varying Lambda, photon observables, or solution of nonlinear high-frequency PDE. Strong target with singular/null-excluded geometry and a fixed non-de Sitter history on a broad timelike subcone remains open. Next investigate characteristic nonlinear perturbations and nonlinear weak limits, or allow anisotropic first-null data. No claim of literature priority.
