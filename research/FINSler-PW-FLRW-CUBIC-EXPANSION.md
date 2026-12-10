# Explicit cubic angular expansion of the tuned PW cosmology

10 December 2026. Follow-up to FINSler-PW-VARIABLE-LAMBDA-FLRW.md. Same conventions and example: A=T², Lambda_PW=18/T², q=T⁴|w|²/(y^T)², k=1/2, C=9/2. This calculation was actually executed in exact Python Fraction arithmetic using the generalized radial formulas from the preceding note, including the sqrt(q) weights of the off-diagonal matrix entries. It independently checks the earlier first-order coefficients within the same radial convention, not a new full-coordinate derivation.

Solving the coefficient equations [q^(j-2)]E=0 successively for j=2,...,6 yielded:
j | profile coefficient | coefficient of new unknown in E
2 | 0 | 120
3 | -1/595 | 3570
4 | -176/101745 | 28728
5 | -227846281/148722362250 | 132660
6 | -26435559547/20107263376200 | 446160

All residual coefficients through q^4 vanished exactly. The coefficient of q^j in the PW contractions depends on p through q^(j+2). The values below are coefficients from q^0 through q^3, in proper-time units unless noted.

L/(y^T)^2: -1, 1, 0, -1/595
T G^T/(y^T)^2 = 2U-1: 0, 1, 0, 9/595
T G^i/(2 y^T y^i) = V: 1, 0, 6/595, 362/33915
T² Ric/(y^T)^2: -6, 10, 12/17, 5526/11305
T² Ric/L: 6, -4, -80/17, -11768/2261
T² g^{ij} Ric_ij: 72, 240/17, 27456/1615, 1238201712/64381975
T² Pcal: 0, -324/17, -36528/1615, -232054608/9197425
T² (g^{ij} Ric_ij + 2 Pcal): 72, -24, -480/17, -70608/2261

In the orthonormal background frame e0=partial_T, ei=T^-2 partial_i, put u_i=T² w_i/y^T. Define the vector of covector components v=(-q,u_i). The mean Cartan and Landsberg covectors are C=(2 tau1/y^T) v and P=(4 m/T) v. Their scalar multipliers have coefficients
2 tau1: 0, -6/85, -1542/11305, -87031292/450673825
4 m: 0, 36/85, 1488/2261, 10425428/12876395.
The exact fundamental tensor in this frame has g00=p-q p'+2q²p'', g0i=-2q p''u_i, gij=p' deltaij+2p''u_i u_j. The expansions are g00=-1-2q³/119+O(q⁴), g0i=12 q² u_i/595+O(q^(7/2)), gij=(1-3q²/595-704q³/101745)deltaij-(12q/595+1408q²/33915)u_i u_j+O(q⁴). Through order q³ the inverse is obtained by negating diagonal block perturbations and keeping mixed perturbations; quadratic products start at q⁴. Coordinate components follow by multiplying each spatial covariant index by T² (contravariant by T^-2).

The sum of contractions is also exactly 6 Ric/L +2 Lambda_PW by the PW equation. The displayed series satisfies that equality term by term. The un-divided residual through q⁴ was checked using the original radial formula, not just this equality. These are local Taylor expansions of the earlier analytic solution, not a new closed form or global causal statement. No new PW action, Lean check, or observational claim.
