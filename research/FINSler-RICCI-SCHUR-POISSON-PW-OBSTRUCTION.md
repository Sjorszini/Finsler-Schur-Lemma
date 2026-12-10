# Exact vacuum PW reduction for the critical Poisson–Randers family

11 December 2026. Author explicitly asks to test the general conic manuscript construction against the vacuum Pfeifer–Wohlfarth equation. This is separate from the manuscript itself; do not modify that paper to impose PW unless asked. Result: the entire stationary Poisson family, even with the earlier twist, cannot have a nonzero Einstein coefficient in vacuum PW in dimension four. There are nontrivial Ricci-flat scalar-PW solutions in mixed transverse signatures; the usual Lorentzian timelike-signature version (h negative definite, F² positive) only has the locally Minkowski case within this ansatz.

## Definitions and conventions

Use Heefer thesis arXiv:2404.09858v3, equations (7.3), (4.6), (4.9), read directly in accessible PDF text (the page image endpoint failed). Full spray xddot+G=0, N=G_y/2, L=F². The vacuum equation, divided by its nonzero factor, is
    E=-3 Ric/L+g^{mu nu} R_{mu nu}
      +g^{mu nu}[barpartial_mu(nabla^D S_nu)-S_mu S_nu+nabla^C_{delta_mu} S_nu]=0.
Here R_{mu nu}=Ric_{y^mu y^nu}/2, S is the mean Landsberg tensor. As B-C=g^{-1}S_{ijk}, the last two horizontal terms combine to g^{mu nu} nabla^B_{delta_mu} S_nu. This is exact, with no weak-Landsberg assumption.

Let dim N=3, h any pseudo-Riemannian metric, phi>0, omega=dt+theta (theta on N), a=omega(y), w=y_N, Q=h(w,w), r=sqrt(a²+phi Q), F=(r+a)/phi, domain r>0,F>0. The untwisted manuscript has theta=0. Use the already proved exact Ricci formula
    Ric=Ric_h(w,w)-F C(w)+lambda0 F²,
    Omega=d theta, C_i=nabla^j Omega_ji,
    lambda0=D/2, D=Delta_h phi+Omega_ij Omega^ij/2.
Write c=d phi, W=grad_h phi, q=h(W,W), b=c(w), m=F_y, H=Hess_h phi, d_i=Omega_ij w^j, e=h^{-1}(c,d), d²=h^{-1}(d,d), K=F c-b m-d. Transverse covectors are extended by zero on partial_t. Here D denotes a scalar trace, not a spray difference; use Delta G for the manuscript's spray difference.

## Determinant and Landsberg curvature

In the basis y and V_i=partial_i-(theta_i+y_i/F)partial_t, g is block diagonal with entries F² and F h_ij/r. The determinant of the basis change is r, since a+Q/F=r. Therefore det g=(F/r)^5 det h. The mean Cartan tensor is
    I=(5/2)(m/F-r_y/r)=(5/(2r))(omega-a m/F).
F and r are conserved along canonical geodesics by autonomy and cyclic momentum. m is dynamical parallel and Berwald-horizontal parallel (differentiate delta F=0). Set k=5/2. At a point use h-normal coordinates and gauge theta=0, partial_i theta_j=Omega_ij/2. The full spray is given in the earlier Brinkmann note:
    G^i=Gamma^i_jl w^j w^l-F Omega^i_j w^j+F² W^i/2,
    G^t+theta_i G^i=partial_i theta_j w^i w^j-F b.
Then nabla^D omega=-(d)/2+(b m+F c)/2 and dynamical derivative of a is F b. This yields exactly
    S=nabla^D I=k K/(2r)=5(F c-b m-d)/(4r).
For theta=0 this follows directly from N^t=-(b m+F c)/2.

Useful angular contraction identities: g^{-1}(m,m)=1; g^{ij}=w^i w^j/F²+(r/F)h^{ij}; g^{-1}(m,c)=b/F. K is angular, and g^{-1}(K,K)=(r/F)(F² q-2F e+d²). In the chosen gauge delta r=K/2.

Define Htilde=H-(1/2)h OmegaSharp², a symmetric transverse form with Htilde(w,w)=H(w,w)+d²/2, trace_h Htilde=D. Put P_i=(nabla_w Omega)_ij w^j. Dynamical differentiation gives
    nabla^D S=k/(2r)[F Htilde(w,.)-Htilde(w,w)m-P].
Indeed w has h-acceleration F OmegaSharp w-F² W/2; nabla^D c=H(w,.)+(e-Fq)m/2-F OmegaSharp(W)^flat/2; nabla^D d=P+F OmegaSharp²(w)^flat/2-F² OmegaSharp(W)^flat/2+(d²-F e)m/2; S(b)=H(w,w)+F e-F²q/2.

Taking vertical divergence, using g^{mu nu} barpartial_mu m_nu=3/F, yields
    g^{mu nu} barpartial_mu(nabla^D S_nu)
      =5D/4-5(H(w,w)+d²/2)/(rF)-5 C(w)/(4F).
For clarity: for a transverse symmetric Htilde, the trace of the vertical derivative of F Htilde(w,.)-Htilde(w,w)m is r D-3 Htilde(w,w)/F. Differentiating the factor 1/r adds -Htilde(w,w)/(rF) inside the same k/2 coefficient. The P term has zero contraction with r_y, and its vertical divergence is (r/F) C(w).

For the Berwald horizontal derivative use nabla^B m=0 and delta r=K/2. In the normal gauge the contractions are
    F tr_g(nabla^B c)=F tr_g H-2Fq+(5/2)e,
    g^{-1}(delta b,m)=H(w,w)/F+e-Fq/2,
    tr_g(nabla^B d)=(r/F)C(w)-3e/2+3d²/(2F)-r Omega_ij Omega^ij/2.
These follow from N^i_mu=[(-d^i+F W^i)m_mu-F Omega^i_mu]/2 in normal coordinates, with Berwald symbols barpartial_nu N^i_mu. In the trace of the derivative of K the Hessian longitudinal components cancel. Differentiating 1/r adds -k g^{-1}(K,K)/(4r²). Hence
    g^{mu nu} nabla^B_{delta_mu} S_nu
      =5D/4-5(F²q-2F e+d²)/(2rF)-5 C(w)/(4F).

## Exact PW residual

Tracing the vertical Hessian of the Ricci formula gives
    g^{mu nu} R_{mu nu}=Ric_h(w,w)/F²+(r/F) scal_h
                          -5 C(w)/(2F)+4 lambda0.
Combine all terms:
    E = -2 Ric_h(w,w)/F²+(r/F) scal_h -2 C(w)/F
        +3D -5[H(w,w)+d²-F e+F²q/2]/(rF).
For theta=0, C=d=e=0 and D=Delta phi. This is the simple general PW identity for the manuscript family, including curved h and without assuming Einstein.

At a fixed base point and fixed w, varying y^t sufficiently large and positive varies F over an interval. Use rF=(phi F²+Q)/2. Multiply E=0 by rF. The coefficients of F^-2 and F^-1 are respectively
    -Q Ric_h(w,w)+Q² scal_h/4,    -Q C(w).
For every nonnull w these must vanish. By continuity and polarization, Ric_h=(scal_h/4)h and C=0. Since dim N=3, tracing gives scal_h=0 and hence Ric_h=0. Thus any vacuum PW solution in this family is Einstein, with coefficient D/2. Conversely after these vanish the remaining polynomial in F reduces precisely to
    3 phi D=5q,
    e=0 for all w (equivalently OmegaSharp W=0),
    H(w,w)+d²=(3D/10) Q.
Tracing the last equation gives Delta phi+Omega_ij Omega^ij=9D/10, hence Omega_ij Omega^ij=-D/5. In particular for the untwisted family D=0, H=0, q=0.

For the twisted case one can first differentiate q=(3/5)phi D. Since OmegaSharp W=0, the tensor equation implies H(W,.)=(3/10)D c, so dq=(3/5)D c. Therefore phi dD=0 and D is constant. In fact D must vanish as well in transverse dimension three: suppose D!=0 at a point. Choose a local orientation and write Omega=i_B vol_h, with Omega_ij Omega^ij=2 sigma h(B,B), sigma=(-1)^(negative index of h). Then B is nonnull, spans ker Omega, and div_h B=0 by dOmega=0. The relation OmegaSharp W=0 gives W=f B and q=-3 phi Omega_ij Omega^ij, so f²=-6 sigma phi. Locally f is nonzero and df=f c/(2phi). Therefore Delta phi=div W=q/(2phi)=-3 Omega_ij Omega^ij/2. On the other hand D=-5 Omega_ij Omega^ij and its definition give Delta phi=-11 Omega_ij Omega^ij/2. Contradiction. Thus D=0, and the exact necessary and sufficient conditions for vacuum PW on the entire indicated cone are
    Ric_h=0, C=0, Omega_ij Omega^ij=0, q=0,
    OmegaSharp W=0, H(w,w)=-d².
All such metrics are Ricci-flat. For definite h, Omega=0 and W=0, so locally h is flat (3D Ricci-flat), theta removable by a t-coordinate shift, and phi constant. In the physical timelike Lorentzian convention (+---) with h negative definite and L>0, no nontrivial solution occurs in this ansatz.

A simple nontrivial scalar-PW solution in a mixed transverse signature is theta=0, h=2dv dz+dx², phi=v>0. Then H=0, q=0 and Ric=0, but the mean Landsberg covector is not identically zero. This is a regular conic solution of the scalar equation, not automatically a physically viable spacetime (positive L on the constructed cone need not represent the timelike component for that signature). Another mixed-signature example is h=2dv dz+epsilon dx², theta=v dx, phi=C0+A0 v-epsilon v²/2 restricted to phi>0. Then Omega=dv wedge dx is null, d²=epsilon (w^v)², H=-epsilon dv², C=0, W=phi' partial_z, q=0. All the displayed conditions hold.

## Verification and limitations

Executed exact local Python/SymPy/Fraction Taylor-jet tests at rational base/fiber points for h=+Id and -Id, phi=2+v+v²+z², theta=k v dz (k=0,1), and theta=(k v+v²/2)dz (k=0,1). The first group checks constant Omega, the second checks nonzero divergence. Direct dynamical differentiation of mean Cartan tensor verified S and all its first derivatives; direct Berwald derivative and vertical dynamical derivative contractions verified both formulas above. Outputs (eps,k,vertical, horizontal): constant case (+1,0,-5,15/4), (+1,1,-25/4,5), (-1,0,-35/3,-5/3), (-1,1,-35/4,-25/12); varying case (+1,0,-25/4,5/2), (+1,1,-15/2,15/4), (-1,0,-265/24,-25/24), (-1,1,-65/8,-35/24). The proof is algebraic; these finite checks are not a formal or independent human verification. No assertion about all critical Randers metrics, all conic Einstein metrics, or other Finsler gravity equations. No change to conic Schur manuscript itself. Source: Heefer thesis https://arxiv.org/abs/2404.09858 (sections 4.2 and 7.2). Earlier Poisson and twisted Ricci identities from the research notes.
