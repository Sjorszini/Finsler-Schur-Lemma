# Brinkmann lift and twisted critical Randers Einstein metrics

Follow-up to FINSler-RICCI-SCHUR-POISSON-RANDERS.md and the conic Randers manuscript revision suggestions. This note gives a geometric explanation of the Poisson identity and extends it to nonclosed one-forms. The exact curvature correspondence is proved below (not merely a correspondence of unparametrized geodesics). This is separate from the full-slit non-Randers construction. No PW equation is imposed.

## 1. Statement

Let (N,gamma) be pseudo-Riemannian, phi>0 smooth, theta a smooth one-form on N, and M=R_t x N. Write beta0=dt+theta, a=beta0(y), w=y_N, Q=gamma(w,w), r=sqrt(a^2+phi Q), and define

    F=(r+a)/phi

on the open cone r>0 and r+a>0. Let Omega=d theta, and define div Omega by (div Omega)_i=nabla^j Omega_ji, with indices raised by gamma. Write Omega^2=Omega_ij Omega^ij (no factor 1/2).

Then, with the canonical spray Ricci convention of the earlier notes,

    Ric_F(y) = Ric_gamma(w,w) - F (div Omega)(w)
               + [ (Delta_gamma phi)/2 + Omega^2/4 ] F^2.

In particular, F is Einstein on the entire indicated cone if and only if

    Ric_gamma=0,    div Omega=0.

The Einstein coefficient is then lambda=(Delta_gamma phi)/2 + Omega^2/4.

The unit-norm Randers data are alpha^2=phi^-2 beta0^2+phi^-1 gamma, beta=beta0/phi; beta has squared alpha norm 1. The same Hessian formula as the earlier Poisson note applies with dt replaced by beta0. In particular the fundamental tensor is nondegenerate with the signature of dt^2+gamma on the stated cone. In positive signature precisely the negative partial_t ray is excluded, and the Hessian is zero there. This is a conic metric, not a regular full-slit metric. Sign reversal of L handles the opposite signature with the corresponding reversal of lambda.

Necessity of the two conditions: set w=0 and a>0, which forces the claimed lambda. Then fix any w and vary a through sufficiently large positive values, so all these directions are in the cone and F changes strictly (F_a=F/r>0). The remaining equation Ric_gamma(w,w)-F div Omega(w)=0 at different values of F forces div Omega(w)=0 and Ric_gamma(w,w)=0. Polarization finishes the proof.

## 2. Stationary Brinkmann lift

On R_t x N x R_u put

    ghat = gamma + 2 beta0 du - phi du^2.

The null vector partial_t is parallel because its metric dual du is constant in coordinates and the metric is t-independent. The vector partial_u is Killing. For positive gamma this is a Lorentzian metric. It is not necessary to assume the hypersurfaces u=constant are spacelike; in fact they are null. In mixed signature this is a pseudo-Riemannian lift.

Let c=du(Y), and write Y=(y,c). The lifted Lagrangian is
    Lhat=Q+2 a c-phi c^2.
The positive root c=F(y) is the null graph, and Lhat_c=-2r on the graph. Along its affinely parametrized null geodesics c is constant (parallel null Killing vector), and r=phi c-a is constant (Killing momentum of partial_u). Differentiating the implicit null equation gives
    F_y=Lhat_y/(2r), F_x=Lhat_x/(2r).
Thus the ambient Euler-Lagrange equations project to the Euler-Lagrange equations for F, and c=F constant means they are the canonical Euler-Lagrange equations for F^2 as well. Conversely every F geodesic lifts by integrating u'=F; uniqueness of regular geodesic ODEs gives the stated affine spray correspondence. This uses the specific stationary Brinkmann lift, not a claim about affine parameters of arbitrary Fermat geometries.

For clarity the exact half-spray coefficients of the ambient metric are, with spatial indices on N,
    Ghat^u=0,
    Ghat^N=G_gamma - (c/2) Omega^sharp(w) + (c^2/4) grad_gamma phi,
    Ghat^t+theta(Ghat^N)=(1/2)(partial_i theta_j) w^i w^j - (c/2) d phi(w).
Here (Omega^sharp)^i_j=gamma^ik Omega_kj. These follow from the transverse Euler-Lagrange equation and constancy of a-phi c; the expressions are valid also away from the null graph. The base spray is G=Ghat^x(x,y,F).

## 3. Exact Ricci correspondence (short spray proof)

Use x for all n base coordinates including t, y for their velocities, c for the extra velocity, and note independence of the coordinate u. On the null graph put
    A=partial_y Ghat^x (holding c fixed), B=partial_c Ghat^x.
Then N=partial_y G=A+B tensor F_y, where F_y is a row covector.

First F_y B=0. Indeed implicit differentiation gives F_y=(F beta0+gamma(w,.))/r. From the ambient spray formulas
    B^N=-(1/2) Omega^sharp(w)+(F/2) grad phi,
    B^t+theta(B^N)=-d phi(w)/2,
so the two gradient terms cancel and the skew term vanishes. Hence div_y G=tr A=div_Y Ghat on the graph.

Second F_x=F_y A. The horizontal derivative of Lhat for its Levi-Civita spray vanishes; since Ghat^u=0, in base directions this reads Lhat_x=Lhat_y A (row convention with the derivative index as the column). Differentiating the null equation then proves the assertion.

Write Jhat=div_Y Ghat, J=Jhat(x,y,F). The two terms -y^i J_xi+2G^i J_yi agree with the corresponding ambient terms evaluated on the graph: the extra chain-rule term is Jhat_c(-y F_x+2G F_y)=0 because the canonical spray preserves F. There is no u-derivative and Ghat^u=0.

The base divergence term changes by 2 F_x B, while tr(N^2)-tr(A^2)=2 F_y A B+(F_y B)^2=2 F_y A B. They cancel by the horizontal identity. Thus the exact canonical spray formula for Ric gives

    Ric_F(y) = Ric_ghat(y+F partial_u,y+F partial_u).

This proves a curvature statement, not only projective equivalence. The proof uses the standard half-spray convention xddot+2G=0; the manuscript's full spray is 2G.

## 4. Ambient curvature

For the stationary lift the only potentially nonzero Ricci components are

    Rhat_ij=Rgamma_ij,
    Rhat_ui=-(1/2) nabla^j Omega_ji,
    Rhat_uu=(1/2) Delta_gamma phi+(1/4) Omega_ij Omega^ij.

All components with a t index vanish. One quick derivation uses the nonzero spatial-upper Christoffel blocks
    Gammahat^i_jk=Gammagamma^i_jk,
    Gammahat^i_uj=-(1/2)(Omega^sharp)^i_j,
    Gammahat^i_uu=(1/2)(grad phi)^i,
with all upper-u and lower-t components zero. In the Ricci contraction the upper-t blocks do not contribute, by t-independence and vanishing lower-t blocks. The mixed component is the gamma divergence of the skew connection block (its trace is zero); the uu component is the gamma divergence of grad phi/2 minus the trace of the square of the skew block. Since tr((Omega^sharp)^2)=-Omega_ij Omega^ij, this yields the displayed formulas in arbitrary signature. Combining with section 3 proves section 1.

## 5. New explicit nonclosed example, all dimensions

Let gamma be Euclidean on R^(n-1), with coordinates v,z and further Cartesian coordinates if needed, theta=k v dz (constant k!=0), phi=e^(2v). Then Omega=k dv wedge dz is parallel, hence divergence free, and Omega^2=2 k^2. The exact globally base-defined positive-definite conic metric is

    F=e^(-2v) [ sqrt((y^t+k v y^z)^2+e^(2v)|w|^2) + y^t+k v y^z ],
    lambda=2 e^(2v)+k^2/2,
    d lambda=4e^(2v) dv.

This again omits precisely one ray in each tangent space and has nowhere-vanishing d lambda. The metric is not a mere t-coordinate change of the untwisted family: beta wedge d beta=phi^-2 (dt+theta) wedge Omega is nonzero for k!=0. A t shift only changes theta by an exact form. The same construction in arbitrary transverse signature works with the signs of the Laplacian and the contraction Omega^2 included.

In n=3 with positive gamma, any divergence-free Omega is a constant multiple of the area form on a connected transverse surface. Flat gamma, constant k, and arbitrary positive phi therefore give a direct extension of the earlier Poisson class. For constant k, any smooth local lambda is realizable by solving Delta phi=2 lambda-k^2 and shifting phi by a constant to make it positive. This is local in the base, not a compact-base existence theorem.

## 6. Why this is useful for the manuscript

In the untwisted Ricci-flat case the lift has Ricci tensor lambda du^2, not lambda ghat. The usual pseudo-Riemannian contracted Bianchi identity is compatible with arbitrary transverse lambda because du is parallel and the vector dual to du is partial_t, which annihilates lambda. In particular the lift explains how the Finsler Einstein coefficient can vary without violating the ordinary pseudo-Riemannian Schur lemma. The ambient scalar curvature is zero in this case. This is a purely geometric interpretation, not a physical field-equation or matter model.

Suggested optional manuscript paragraph: "The above construction admits a stationary spacetime interpretation. The critical Randers metric is the Fermat metric of the Brinkmann metric gamma+2 dt du-phi du^2. Its parallel null vector partial_t ensures that the canonical geodesic sprays are related with affine parametrizations. In this case the Finsler Ricci scalar equals the Ricci contraction of the lift along the associated null direction, so the Poisson identity is simply the Ricci formula for a Brinkmann metric." If the note is to stay very brief, keep the direct rank-two proof as the main proof and use the lift as a concluding remark; the twisted theorem could instead be a separate follow-up.

Literature context: the general stationary Fermat construction and Eisenhart-Duval/Brinkmann lift are known, e.g. arXiv:1201.1841, "Conformally standard stationary spacetimes and Fermat metrics"; "Fermat Metrics", Symmetry 13 (2021), 1422; "Cosmological aspects of the Eisenhart-Duval lift", EPJC (2018), doi:10.1140/epjc/s10052-018-5789-x. Search results and abstracts checked; no exhaustive priority claim, especially for the specific Ricci correspondence or its critical Randers application. The derivation above is independent.

Verification actually executed in a local container: a direct symbolic four-coordinate Levi-Civita Ricci tensor computation for gamma=diag(eps,1), theta=A(v) dz, phi=phi(v), eps=+1 and -1, verified Rhat_uz=-eps A''/2 and Rhat_uu=eps(phi''+(A')^2)/2. Direct Finsler canonical spray equation and Ricci formula at rational test points for A=v+v^2, phi=1+v+v^2 also passed in both signatures (including nonzero div Omega). Script retained. The mathematical derivation is general; the finite symbolic checks do not substitute for it. No Lean check or independent human review. The previous binary PDF upload blocker remains; no PDF bytes uploaded in this follow-up.
