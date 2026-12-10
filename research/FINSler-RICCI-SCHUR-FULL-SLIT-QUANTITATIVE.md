# Quantitative full-slit Ricci–Schur construction and independent audit

10 December 2026. Follow-up to FINSler-RICCI-SCHUR-FULL-SLIT-EXISTENCE.md. The previous implicit-function proof has been rechecked, including an independent exact multivariate Taylor-jet canonical-spray/Ricci calculation at two rational points. This note replaces the abstract smallness assertion by an explicit contractive construction in every n>=3. It does not claim elementary closed form, completeness, Lean verification, or independent human review.

## 1. Explicit theorem and iteration

Use the preceding note's variables w=|x|²-(x·y)²/|y|², s=(x·y)²/|y|², profile f=1+h with h(0,s)=0, exact normalized curvature R(f), triangular derivative Lscript, and weighted spaces X,Y with K=10. Work also over the complex numbers for Cauchy estimates. Write N(h)=R(1+h)-Lscript h. For n>=3 put

    rho=10^-4, delta=4*10^-9/(n+1), epsilon=delta/5.

The map
    H(h)=Lscript^-1 [epsilon(w+s)(1+h)-N(h)]
is a contraction of the closed X ball of radius delta into itself, with Lipschitz constant <0.151 (uniformly in n). Start h_0=0 and iterate h_(j+1)=H(h_j). Then h_* is its unique fixed point there and f=1+h_* has R(f)=epsilon(w+s) f. The normalized Lagrangian is positive definite on the entire slit over |x|<1/4; its fundamental tensor differs from the identity by <=500 delta in Euclidean operator norm. For an explicit coefficient lambda=|x|² define c=epsilon^(-1/4) and

    L_*(x,y)=|y|² [1+h_*(c² w,c² s)],
    M={|x|<epsilon^(1/4)/4}.

The scaling identity gives Ric_L*=|x|² L_* exactly. In n=3 the certified radius is approximately 0.00094015; in n=4 approximately 0.00088914. These are conservative lower guarantees, not numerical endpoint radii or singularity claims. There is no excluded nonzero velocity. This is a constructive definition of the exact metric, not a finite truncated Taylor approximation.

The linear inverse is explicit: with S diagonal as in the preceding note, Q=(Lscript+S)S^-1, ||Q||<=0.47, Lscript^-1=-S^-1 sum_(k>=0)Q^k. On each homogeneous degree the Q action strictly increases w degree and hence the inverse is a finite triangular sum. Contraction error satisfies ||h_*-h_j||_X <=0.151^j ||h_1||_X/(1-0.151). The same error in the fundamental tensor on the physical ball is at most 500 times this bound. For j=1, h_1=epsilon[-ws/(10(n-1))-(11n-4)w²/(60(n²-1))]. No need to compute higher Taylor jets to establish exact existence.

## 2. Quantitative nonlinear estimates

Let Z be the graph algebra from the previous proof, with norm the Y norm plus the four weighted first derivatives w partial_i, s partial_i (i=w,s) and four ordered weighted second derivatives ws partial_i partial_j (i,j=w,s). Its norm is already submultiplicative: the sum of Leibniz cross terms in second derivatives is bounded by the product of the sums of first-derivative norms (the w/s groups occur in the two opposite orders). All other product terms are bounded by the corresponding graph-norm products. In particular ||w||_Z=1.2, ||s||_Z=2.1, and multiplication/inversion obey the usual Banach-algebra estimates.

For a monomial operator M=w^a s^b partial_w^c partial_s^d with E=a+b-c-d>=-1 and (a-1)_++(b-2)_+<=E+1, the exact coefficient ratio in the preceding note gives the explicit upper bound
    ||M||_(X->Y) <= K^(c-a-1) (a+1)^a max(1,b)^b 2^((b-2)_+) /4.
Indeed kappa=(n-1)/2>=1, j-1+kappa>=j, (2l+2)(2l+3)>=4(l+1)^2, and the factorial products are bounded by (a+1)^a j^a and max(1,b)^b (l+1)^b; the total degree m=j+l>=1 supplies the remaining negative powers. Compose the eight primitive maps with each of the nine graph operators (including identity), expand by Leibniz, and apply this criterion to every nonzero term. The 46 distinct monomial operators all satisfy it. This yields the following uniform X->Z operator bounds:
    h: 0.91; h_w: 9.1; h_s: 0.91;
    s h_ss: 3.49; s h_sw: 34.9;
    ws h_ss: 1.813; ws h_sw: 18.13; ws h_ww: 181.3.

At ||h||_X<=rho these give ||f-1||_Z<=0.91 rho and ||ell||_Z<=10.01 rho. For T and Delta in the exact spray formula,
    ||T-1||_Z <= (0.91+3.3*10.01+2*(1.813+2*18.13+181.3))*rho
                =472.689 rho,
    ||Delta-1||_Z <= ||T-1|| +0.91 rho(1+||T-1||)+2.52(10.01 rho)^2
                  <0.047367.
Thus both inverse factors exist throughout this complex X ball, with ||f^-1||<=1/(1-0.91rho) and ||Delta^-1||<=1/(1-0.047367). Substitution into the spray expressions gives A0=||a||_Z<0.000051551 and B0=||B||_Z<0.005033450. For example
    B0 <= [(1+0.91rho)(2*0.91+4*9.1+4*(3.49+34.9))*rho
               +4.2*(10.01rho)*(0.91rho)]/[4(1-||Delta-1||)],
    A0 <= [(0.91rho)/2+1.2*(10.01rho)*B0]/(1-0.91rho).
With P=A0+B0, the exact curvature formula yields
    ||R(1+h)||_Y <= 5(n+1)P+(4n+16)P² < (n+1)/20 = M_n.
For the first inequality use ||J||,||sJ_s||<= (n+1)P, ||sJ_w||<=(n+3)P, ||w||_Y=.1, ||s||_Y=1. The linear terms contribute at most (3n+9)A0+5(n+1)B0, and the nonlinear terms are bounded using the graph first derivatives and these three J bounds. In particular the complex analytic curvature map is uniformly bounded on the radius-rho ball.

Cauchy estimates on complex lines now imply
    ||N(h)||_Y <= M_n (d/rho)^2/(1-d/rho)  for ||h||<=d<rho.
For ||h||<=delta and ||v||<=1 apply the one-variable Cauchy derivative estimate to N(h+z v) on |z|=delta, giving
    ||DN(h)|| <= 4 M_n delta/rho²/(1-2delta/rho).
The preceding note proves ||Lscript^-1||<=100/53 and ||h||_Y<=||h||_X. Since ||epsilon(w+s)||_Y=1.1 epsilon=0.22 delta, we get
    ||H(h)||_X/delta <= (100/53)[0.22(1+delta)+ M_n delta/rho²/(1-delta/rho)] <0.453,
    ||DH(h)|| <= (100/53)[0.22delta+4 M_n delta/rho²/(1-2delta/rho)] <0.151.
The worst constants occur at n=3 since M_n delta is constant and delta decreases with n. Banach's fixed-point theorem proves the claimed exact convergence independently of the abstract implicit-function theorem.

On |x|<1/4, K w+s <=10/16<1, so Y norms bound absolute values on the entire unit velocity sphere. The fundamental tensor is linear in f and its first and second derivatives; from the exact plane block [[f,z sqrt(w) ell],[z sqrt(w) ell,T]] and transverse eigenvalue f-s ell, the same primitive estimates give ||g_L-Id||op<=500||h||_X (also for differences of profiles). Indeed |z|sqrt(w)<=|x|²/2 and Tdiff<=472.689||h||. The bound extends to axial/equatorial directions by continuity. Uniform positivity and reversibility are then immediate; scaling does not change the normalized tensor bound. Ricci equality is preserved by pullback under dilation and constant metric rescaling, with lambda transforming by c² and the original source epsilon c²|x|². The final coefficient is epsilon c^4 |x|²=|x|².

## 3. Actual checks in this follow-up

The new check script derives the monomial operator symbolically, including j>=1,l=0 boundary cases, enumerates all 46 graph derivative monomial types, and verifies the rational constants and contraction inequalities. This is independent of the prior script's evaluation. A second coordinate check uses a sparse four-jet Taylor algebra over rational numbers directly in all six coordinates (x,y) in n=3, differentiates L and solves for G and its first and second derivatives using the canonical Euler-Lagrange linear system. For the trial profile f=1+w/5+s/7+2ws/13-w²/11+s²/19, exact Ricci values at two rational (x,y) points equal the invariant Ricci expression (approximately -2.95750463646 and -0.800765696654). The values themselves are not Einstein claims; they verify the formula on a general nonquadratic trial profile. The check is finite, whereas the derivative estimates and contraction proof establish exact existence. No new numerical evaluation of the infinite metric was performed.

Literature search: Bao–Robles, Ricci and flag curvatures in Finsler geometry (MSRI volume 50), and Villaseñor arXiv:2304.08933 explicitly treat the general Einstein–Schur problem; known weakly Landsberg and Ricci-quadratic rigidity do not contradict this metric. Existing spherically symmetric constant-Ricci literature does not immediately settle variable coefficients. No exhaustive priority claim. An attempted open of the Villaseñor HTML version failed; search abstracts/metadata only used in this follow-up, not a full-text proof comparison. Main next task is independent human review of the analytic proof, followed by a short standalone paper. Closed-form search remains open.
