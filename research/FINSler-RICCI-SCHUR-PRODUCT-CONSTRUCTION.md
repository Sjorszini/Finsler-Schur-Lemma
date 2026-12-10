# Elementary Ricci–Schur counterexamples from Einstein products

10 December 2026. Author explicitly requests simple explicit examples or general results with few assumptions. Avoid increasingly specialized Taylor classifications. Generalizes the prior 4D product counterexample to both signatures and arbitrary dimension, with an exact converse within the product construction. A direct 3D check and arbitrary-dimensional rank-one trace check executed successfully. Full-slit regularity remains open. Original Einstein–Killing manuscript and Lean tree unchanged.

## The construction

Let n>=3, (N,gamma) any Riemannian manifold of dimension n-2, M=R² x N, a=dt(y), d=dv(y), w=y_N. For epsilon=+1 or -1 set

 h=dt²+epsilon(dv²+gamma), alpha=sqrt(h(y,y)), F=alpha+a,
 L=epsilon exp(4kv) F²,

where k is a nonzero real constant. In positive signature use the entire slit except the negative t-axis ray per fiber; in Lorentzian signature use the forward h-timelike cone a>0, h(y,y)>0. Then the exact identity is

 Ric_L = Ric_gamma(w,w) - (n-3) k² gamma(w,w) + (5-n) k² exp(-4kv) L.

In particular L is Einstein if and only if Ric_gamma=(n-3) k² gamma. Necessity follows by evaluating at w=0 first to determine lambda and then varying w in the regular domain; sufficiency is the identity. Its Einstein coefficient is (5-n)k² exp(-4kv), nonconstant everywhere for n!=5. Choose the round sphere of radius 1/|k|, or any Einstein factor with that normalization. In n=3 take N=R with gamma=dx²; the Ricci condition is automatic, and this gives elementary flat-background three-dimensional examples with lambda=2k² exp(-4kv). In n=4,k=1 recovers the author's preferred explicit Lorentzian S² product. Dimension five is covered separately by the previous flat critical Randers examples with arbitrary time-dependent conformal factor, not by nonzero lambda in this particular product.

Signature: for epsilon=+1, F is a critical Randers function, smooth on slit, positive except negative t-axis, Hess(F²)/2=dF²+F Hess alpha positive definite where F>0; zero Hessian on excluded ray. For epsilon=-1, Hess alpha negative semidefinite with kernel y on forward cone, so -dF²-F Hess alpha positive on ker dF, negative on span(y), signature (-,+,...,+). The conformal factor preserves signature. Lorentzian cone boundary is not L-null: L tends to a negative nonzero value and vertical derivatives are singular. Neither signature gives a regular full-slit counterexample.

## Short proof

xi=partial_t, b=dv, W=h^-1 b=epsilon partial_v are parallel. Thus L0=epsilon F² has Levi-Civita spray G_h. For conformal multiplier exp(4kv), the canonical spray difference in xddot+2G=0 convention is k D with

 D=d y+alpha d xi-alpha F W.

This follows from the usual conformal spray formula 2k d y-k L0 g0^-1 b, where L0 g0^-1 b=alpha F W-alpha d xi+d y; verify by multiplying by half-Hessian g0. No previous PW identities needed. The h-horizontal derivatives of D vanish. With l=h(y,.)/alpha,

 N_D=d I+(y+alpha xi) tensor b+d xi tensor l-W tensor [(2alpha+a)l+alpha dt].

Rank-one contractions using b(W)=epsilon, l(W)=d/alpha give
 tr N_D=(n-1)d,
 tr N_D²=(n+1)d²-2epsilon(3alpha+a)F,
 b(D)=d²-epsilon alpha F.

Consequently
 Ric_L-Ric_h=k²[2(n-1)b(D)-tr N_D²]
 =k²[(n-3)d²-2epsilon((n-4)alpha-a)F]
 =k²[epsilon(5-n)F²-(n-3)gamma(w,w)].
Here alpha²=a²+epsilon(d²+gamma(w,w)); Ric_h=Ric_gamma on transverse vectors for either signature. This proves the claimed formula.

## Verification and novelty

Actually executed /tmp/schur_product_audit.py: general n symbolic rank-one trace and curvature algebra; independent complete 3-coordinate vertical Hessian, canonical spray and Ricci for both epsilon=±1 with flat N=R. All checks passed. For arbitrary gamma the proof is tensorial; no claim of independent coordinate test on every Einstein manifold. Previous explicit 4D independent tests retained. No Lean or peer review. Current web search found Tang–Yu arXiv:1705.11111 on constant Ricci singular Randers, and Einstein–Kropina paper arXiv:2606.07121 explicitly noting open pseudo-Finsler Schur question; no exhaustive priority claim. Do not equate this conic result with resolution of classical full-slit positive-definite Ricci–Schur. Next prioritize simplest exact full-slit or regular null-boundary counterexamples and broad intrinsic Schur theorems, not technical hypotheses excluding isolated Taylor orders.
