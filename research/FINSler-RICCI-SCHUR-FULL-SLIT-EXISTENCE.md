# Full-slit positive-definite counterexamples to Ricci–Schur by analytic implicit function theorem

10 December 2026. Author explicitly returns from PW cosmology to the full-slit Ricci–Schur problem, in any signature. This note gives a new exact analytic construction, not a formal series or conic example. The key is a spherically symmetric BASE ansatz on a ball and a weighted analytic power-series Banach space on which the full linearized Ricci operator is invertible, with enough control of all nonlinear derivative expressions. No PW imposed. The result should undergo independent mathematical proof review before a definitive publication/priority claim.

## 1. Theorem

For every n>=3 and every real-analytic function Lambda(u) near u=0, there is a sufficiently small open ball M centered at 0 in R^n and a real-analytic reversible positive-definite Finsler Lagrangian L on ALL of TM minus the zero section such that

    Ric_L(x,y)=Lambda(|x|²)L(x,y).

Ric is the trace of the canonical spray curvature, xddot+2G=0, g_L=(1/2)L_yy. In particular Lambda(u)=u gives an exact nonconstant Einstein coefficient, with d lambda nonzero off the center. Restrict to a smaller open ball not containing the center if lambda>0 and d lambda nowhere zero are desired. This is a local-in-base result; no global R^n or completeness claim. A full-slit domain over the open base ball meets the usual positive-definite Finsler regularity condition. Unlike prior critical Randers and cosmological examples, no velocity direction is excluded.

## 2. Spherically symmetric ansatz and invariant Ricci equation

Use Euclidean inner products and define r=|y|>0, e=y/r, z=x·e, X=x-z e, w=|X|², s=z². Then w+s=|x|², and L=r² f(w,s), with f(0,s)=1. This last condition is a chosen normalization/free boundary datum, not a restriction assumed for all spherical metrics.

Let f_w,f_s denote partial derivatives. Write ell=f_s-f_w, and put

    T=f+(w-s)ell+2ws(ell_s-ell_w),
    Delta=f T-ws ell²,
    B=[f(2f_s-4f_w+4s(f_ss-f_sw))-2s ell f_s]/(4 Delta),
    a=f_s/(2f)-w ell B/f,
    J=(n+1)a-(n-1)B+2w(B_s-B_w).

These are analytic rational jet expressions near f=1. The exact spray is G=r²(z a e+B X), or equivalently

    G^i=a(x·y)y^i+B[|y|² x^i-(x·y)y^i].

The exact Ricci scalar divided by r² is the following analytic expression, denoted R(f):

    R(f)=2[a+2s a_s+2w B_w+(n-1)B]-J-2s J_s
         +2[s a J+w B(J+2s(J_s-J_w))]
         -4s a²-4w B[a+2s(a_s-a_w)-B]
         -s[a-B+2w(B_s-B_w)]²-(n-2)s(a-B)².

Thus the Einstein equation is R(f)=Lambda(w+s)f.

Derivation: first view f as a function of w,z, with s=z², and use D=partial_z-2z partial_w for angular variation at fixed x. Let g=Df=2z ell. Vertical differentiation gives L_y=r(2f e+g X). In the e,X/|X| plane the fundamental tensor is [[f,g sqrt(w)/2],[g sqrt(w)/2,T]], with transverse eigenvalue f-z g/2=f-s ell. Its determinant on that plane is Delta. Indeed, under a transverse variation v of y, d e=v/r, d z=X·v/r, d X=-(X·v)e/r-zv/r. At fixed y, L_x=r²(f_z e+2f_w X) and y·partial_x L=r³ f_z. The canonical spray identity is 4g_L G=partial_y(y·partial_x L)-2L_x=r²[f_z e+(D f_z-4f_w) X]. Inverting the plane block gives the displayed a,B. To contract curvature set A=z a and Jbar=z J=(n+1)A-(n-1)zB+w DB. At w>0, vertical derivative of G divided by r has plane block [[2A,(DA-B)sqrt(w)],[2B sqrt(w), A-zB+w DB]], and transverse eigenvalue A-zB. Also div_x G/r²=A_z+2w B_w+(n-1)B, div_y G=r Jbar, (y·partial_x div_y G)/r²=(Jbar)_z, (G·partial_y div_y G)/r²=A Jbar+w B D Jbar. Insert into Ric=2div_x G-y·partial_x div_y G+2G·partial_y div_y G-tr((G_y)²) and substitute z²=s. This gives R(f) above. All formulas without sqrt(w), z denominators extend by continuity through w=0 and s=0. No singularity has been removed by assuming a velocity cone.

## 3. Linearized operator and explicit bounded inverse

Write f=1+h, h(0,s)=0. At h=0, variations of a,B are respectively a1=h_s/2 and B1=h_s/2-h_w+s(h_ss-h_sw). Set J1=(n+1)a1-(n-1)B1+2w((B1)_s-(B1)_w). The full linearized Ricci map is

    D R(1) h = mathscr L h
              =2[a1+2s(a1)_s+2w(B1)_w+(n-1)B1]-J1-2s(J1)_s.

For a monomial w^j s^l, j>=1,l>=0, put kappa=(n-1)/2. Direct differentiation gives exactly

    mathscr L(w^j s^l)= A_jl w^(j-1)s^l + B_jl w^j s^(l-1)+C_l w^(j+1)s^(l-2),
    A_jl=-j(j-1+kappa)(2l+2)(2l+3),
    B_jl=2l(2l-1)[j(2l+3/2)+kappa l],
    C_l=-(2l)(2l-1)(2l-2)(2l-3)/4.

Terms with negative exponents have zero coefficient and are omitted. This is a triangular map from homogeneous polynomials of degree m=j+l divisible by w to all homogeneous polynomials of degree m-1. Its diagonal A_jl never vanishes.

Crucially we need a uniform analytic inverse, not just finite-order triangular solvability. Fix K=10 and weights W_jl=K^j binomial(j+l,j). Let Y be the real Banach algebra of power series F=sum F_jl w^j s^l with norm sum |F_jl|/W_jl. Vandermonde gives W_j1,l1 W_j2,l2 <= W_(j1+j2),(l1+l2), so multiplication is submultiplicative. Every such series converges absolutely and defines an analytic function on K|w|+|s|<1 (normal convergence on compact subsets); indeed W_jl |w|^j |s|^l <= (K|w|+|s|)^(j+l). Derivatives are understood coefficientwise and coincide with analytic derivatives on the open domain.

Define S on series h divisible by w by S(w^j s^l)=d_jl w^(j-1)s^l, d_jl=-A_jl>0. Define X by norm ||h||_X=||S h||_Y. S is an isometric isomorphism X -> Y by coefficient division. This space is complete and continuously embeds in Y: W_(j-1),l/W_jl = j/[K(j+l)], and d_jl>=1.

For l>=1, the norm ratio of the B off-diagonal term to the diagonal S term on any monomial is

    |B_jl|/d_jl * W_(j-1),l / W_j,(l-1)
    = [2l(2l-1)/((2l+2)(2l+3))] *
      [j(2l+3/2)+kappa l]/[K l(j-1+kappa)]
    <= (7/2+1)/K = 4.5/K,

because kappa>=1 and j-1+kappa >= both j and kappa. For l>=2 the corresponding C ratio is <=2/K², since W_(j-1),l/W_(j+1),(l-2)=j(j+1)/(K² l(l-1)), and (j+1)/(j-1+kappa)<=2. Therefore

    ||(mathscr L+S)h||_Y <= (4.5/K+2/K²)||h||_X = 0.47||h||_X.

This is a norm estimate for all series by the triangle inequality. Hence mathscr L S^-1 is -Id plus an operator of norm <1 on Y, and mathscr L:X->Y is a bounded isomorphism by Neumann series. This avoids derivative-loss or exponentially accumulating coefficient-inversion difficulties.

## 4. Analytic nonlinear map: the essential derivative estimates

We must check R(1+h) is analytic from X to Y near h=0, despite its mixed derivatives. Here is a coefficientwise general estimate that controls the exact rational expression.

For nonnegative integers a,b,c,d, let M=w^a s^b partial_w^c partial_s^d and E=a+b-c-d. If E>=-1 and

    max(a-1,0)+max(b-2,0) <= E+1,

then M:X->Y is bounded. Proof: on w^j s^l with j>=1, j>=c,l>=d (otherwise zero), compare its Y coefficient norm to that of S(w^j s^l). The exact ratio is

    K^(c-a-1) * (m-1)!/(m+E)! *
    [(j-c+a)!/(j-c)!]*[(l-d+b)!/(l-d)!] /
    [(j-1+kappa)(2l+2)(2l+3)],

where m=j+l>=1. Since E>=-1, this is bounded by a constant depending only on the monomial operator and K,n times

    m^(-E-1) (j+1)^(a-1) (l+1)^(b-2).

Use j,l<=m and the displayed sufficient condition. This proves the claimed bound by summing absolute coefficients; no estimates on a shrinking complex domain are needed.

For concise product/inverse bookkeeping define Z as the space of F in Y for which all of the following belong to Y:

    w partial_i F, s partial_i F, ws partial_i partial_j F, i,j in {w,s}.

Equip Z with the sum of these norms and ||F||_Y. It is complete: Y convergence implies coefficientwise convergence, so the weighted differential operators are closed in the graph norm. Leibniz gives a bounded product on Z (the mixed second-derivative cross terms factor as (w partial_i F)(s partial_j G) and (s partial_j F)(w partial_i G)). An equivalent constant multiple of the norm is submultiplicative. Thus Z is a unital Banach algebra with analytic inversion near 1 via the Neumann series.

The primitive functions needed for the spray are

    f, f_w, f_s, s f_ss, s f_sw, ws f_ss, ws f_sw, ws f_ww.

Each is a bounded affine map X->Z. To check explicitly, apply the monomial criterion to h and each primitive, and to the primitive after applying any one of w partial_i, s partial_i, or ws partial_i partial_j. For f derivatives of first order, the resulting coefficient monomials have shift E=-1 and a<=1,b<=1. For s times a second derivative, the shift is E=-1 and all resulting a<=1,b<=2. For ws times a second derivative, shift E=0 and all resulting (a-1)_++(b-2)_+<=1 (largest coefficient monomials from derivatives on the function are w²s² for the second-derivative operation, w²s or ws² for first derivative; differentiating prefactors only lowers the required bounds). For f itself shift E=0 and the inequalities hold immediately. This verifies every primitive including its weighted first and mixed second derivatives.

Since w,s are polynomials in Z, the expressions ell,T,Delta,B,a are formed by sums, products and inverses of these primitive functions in Z. At h=0, f=T=Delta=1, B=a=0, so all inverses exist analytically near zero. Therefore h -> (a,B) is analytic X->Z. The exact R(f) expression only needs a,B, weighted first derivatives, and J, s J_s, s J_w. The latter three are in Y and depend continuously linearly on a,B in Z: for instance s J_s=(n+1)s a_s-(n-1)s B_s+2ws(B_ss-B_ws), and s J_w=(n+1)s a_w-(n-1)s B_w+2s(B_s-B_w)+2ws(B_sw-B_ww). Consequently every term of R(f) is a product of Y-valued analytic maps. This proves the claimed nonlinear analyticity with no unbounded differentiation remaining. The proof is not a formal invocation of Cauchy-Kowalevski on a singular angular domain.

## 5. Exact analytic existence and full-slit positivity

Allow any source ell0 in Y and define the analytic map

    Phi(h,ell0)=R(1+h)-ell0(1+h) : X x Y -> Y.

Phi(0,0)=0 and its partial derivative in h there is mathscr L, a bounded isomorphism by section 3. The analytic Banach-space implicit function theorem gives a unique small solution h(ell0) in X for all sufficiently small ell0 in Y. Choose ell0=epsilon(w+s) for sufficiently small nonzero real epsilon. Then f=1+h solves the exact Einstein equation; equality of convergent series is equality of analytic functions on the common domain. In particular this is not just a finite jet or asymptotic solution.

For the resulting L, w,s are nonnegative for real x and y, with w+s=|x|². Choose the base ball small enough that K|x|²<1, so f is analytic for every nonzero y, including w=0 and s=0. At x=0 we have w=s=0, L(0,y)=|y|² and g_L(0,y)=Id. Continuity of g_L on the compact Euclidean unit velocity sphere yields a common smaller base ball on which g_L is positive definite in every direction. Positive two-homogeneity propagates positivity to all nonzero y; Euler gives L=g_L(y,y)>0. Smoothness, positive definiteness and reversibility are global in the velocity slit on this ball. Ricci identity was derived on generic directions and extends to all by smoothness.

To obtain precisely lambda(x)=|x|², take epsilon>0 and set c=epsilon^(-1/4), replace f(w,s) by f(c²w,c²s), shrinking the base ball. This equals c^-2 times pullback of L under x->c x. Constant metric rescaling leaves the spray/Ricci unchanged, while pullback is natural, so the new coefficient is epsilon c^4 |x|²=|x|². More generally, for any analytic Lambda(u) near zero, choose delta>0 small and solve with source ell0=delta² Lambda(delta²(w+s)). It lies in Y and tends to zero there because ||(w+s)^m||_Y=sum_(j=0)^m K^-j <= K/(K-1) and the Lambda series converges near zero. Undo the scaling via f(w/delta²,s/delta²); the resulting coefficient is Lambda(w+s). This proves the theorem for arbitrary radial analytic coefficient.

No hidden direction excluded in the functional-analytic proof. In particular the ordinary positive-definite full-slit problem, not only the broader conic conjecture, has a counterexample if this argument withstands independent review. The previous conformal/one-coordinate obstructions remain valid for those restricted ansatz classes.

## 6. A specific exact metric via convergent recursion

For Lambda(u)=u, let f=1+sum_(m>=1) h_m where h_m is homogeneous degree m in (w,s), divisible by w. For each m, form f_<m from the previous terms and define

    mathscr L h_m = [(w+s) f_<m - R(f_<m)]_(m-1).

The notation extracts homogeneous degree m-1. The equation is triangular because every nonlinear Ricci term of k perturbations of degrees m_i has degree sum m_i-1 (scale w,s together in the exact formula); all m_i>=1. This determines each h_m uniquely by section 3. The implicit-function theorem plus scaling proves convergence of this specific recursion near (0,0). Homogeneous scaling f_c(w,s)=f(cw,cs) gives R(f_c)=c R(f)(cw,cs), algebraically including c=-1 on the analytic domain. Since Lambda=u is odd, uniqueness of the recursion forces f(-w,-s)=f(w,s), so odd h_m vanish.

The leading coefficient in arbitrary dimension is

    h_2= -ws/[10(n-1)] -(11n-4) w²/[60(n²-1)].

For n=3, exact symbolic calculation of the next coefficient gives

    f=1-ws/20-29w²/480
        +7ws³/7200 +1721w²s²/403200
        +2003w³s/403200 +44633w⁴/38707200
        +O((|w|+|s|)^6).

Thus the exact metric is given constructively by a convergent series, not an elementary finite expression. To leading nontrivial base order it is

    L=(1-29|x|⁴/480)|y|²
        +17|x|²(x·y)²/240
        -(x·y)^4/(96 |y|²)
        +O(|x|^8)|y|².

The angular term is smooth at every nonzero y, and genuinely nonquadratic. On sufficiently small ball this is arbitrarily close to Euclidean at x=0 yet has lambda=|x|², nonconstant. By the Ricci-quadratic/ordinary Schur obstruction it cannot be Berwald on the nonconstant-coefficient region. No claim that truncated Taylor metric alone is exactly Einstein.

## 7. Checks and context

Actual executed audits: (i) symbolic monomial linearization for general n,j,l and leading h2; (ii) exact direct full-coordinate canonical spray and Ricci at a rational point for a nonquadratic polynomial profile in dimension 3, using derivatives of L and exact linear solves, agreed with invariant formula; (iii) exact rational computation of h4 and zero second-order Einstein residual in dimension three. Scripts are in research/scripts/schur_full_slit_spherical_audit.py and schur_full_slit_series.py. The main analytic proof, including the full derivative estimate and Neumann inverse, is mathematical, not Lean-checked. An initial SymPy equality test failed due to unsimplified symbolic powers; the normalized expression expanded to zero, and the full direct check passed. The earlier preliminary multi-coordinate linearized example also allowed lambda linear in a base coordinate, unlike the restricted one-coordinate no-go; the present exact radial construction is stronger and does not rely on that calculation. The resonant conformally flat scans reached equatorial data but did not produce matching smooth hemispheres; they are not needed for this proof.

Literature checks in this session: Villaseñor arXiv:2304.08933 treats full-slit positive definite weakly Landsberg rigidity and Ricci-quadratic pseudo-Finsler rigidity; Bao–Robles classical Randers Schur results; existing spherically symmetric Einstein literature generally imposes constant Ricci curvature. No exhaustive priority audit or external peer review yet. This note supersedes the older full-slit open status in the README while preserving that historical note. Next priorities: independently audit every functional-analytic step, prepare a concise standalone mathematical paper, and examine explicit or numerical evaluation of the convergent metric. No PW or cosmological interpretation imposed.
