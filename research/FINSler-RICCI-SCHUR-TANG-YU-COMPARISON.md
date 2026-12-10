# Tang–Yu comparison: critical Randers curvature and variable Einstein coefficient

10 December 2026. Source inspected: Tang and Yu, Some remarks on Einstein–Randers metrics, arXiv:1705.11111v2, https://arxiv.org/pdf/1705.11111 (printed pp. 6–8 and 16–17, including equation images; published 2018). Their Section 10 already explains why ordinary navigation degenerates at b²=1 and reports that their proposed analogous Einstein navigation characterization fails. Do not claim novelty for this observation. Their Theorem 5.1 is stated for constant K; Section 2 defines Ric_F=(n-1)K F² with K constant. No variable-K counterexample is exhibited in the inspected sections. Further priority review remains necessary.

## 1. Pointwise extension of their criterion

On a regular conic domain write Ric_F=ell(x) F², ell=(n-1)K. The algebra of Section 5, in particular rational/irrational separation and equations (5.1)–(5.4), does not use base derivatives of K. The vertical differentiation leading to (5.3) does not differentiate K. Thus the same criterion for b²=1 can be read with K a function, using the same spray identities. For the positive-definite alpha case this is directly within their underlying tensor setting. Formal extension to Lorentzian alpha uses the same algebra on a cone with alpha real and nondegenerate, but their stated theorem is for Riemannian alpha; the independent spray proof in this repository already covers Lorentzian signature.

## 2. Substitution for the product family

Use their convention b_i|j=nabla_j b_i. Write a=e^(2sigma)h, b=e^sigma dt, sigma=2kv, u=d sigma, U=a^{-1}(u,u), X=b^sharp. Then b²=1, u(X)=0 and nabla_i b_j=-b_i u_j. The symmetric and antisymmetric derivatives in their notation satisfy
r_ij=-(b_i u_j+b_j u_i)/2,
s_ij=(b_i u_j-b_j u_i)/2,
s_i=u_i/2.
So equation (5.8) holds with c=0, since r_00=-beta u(y)=-2 beta s_0.

Since sigma has parallel differential with respect to h, its Hessian with respect to a is nabla^a u=U a-2u⊗u. Thus div_a u=(n-2)U and nabla_X u=U b. Direct multiplication gives
t_ij=-(u_i u_j+U b_i b_j)/4,
tr t=-U/2, t_i=-U b_i/4, t=-U/4,
s_0|b=U beta/2.
Equation (5.9) therefore holds identically with c=0.

The divergence of s is
nabla_i s^i_j=(3-n)U b_j/2.
Equation (5.2) with c=0 demands this equal (n-1)(K-U/4)b_j. Hence
ell=(5-n)U/4.
In the product U=4 epsilon k² e^(-4kv), where epsilon=+1 for positive alpha and -1 for Lorentzian alpha. This matches the earlier product formula for Ric_F/F² (not Ric_L/L if L=-F²).

The right side of (5.7), after inserting these values and s_0|0=(U alpha²-2u(y)²)/2, is the quadratic tensor
(ell-n U/2)a+(ell-U/2)b⊗b+(3n-5)u⊗u/4.
Compare Ric_a=Ric_h+(n-2)(u⊗u-U a). Equality is equivalent to
Ric_h=(n-3)[U(a-b⊗b)-u⊗u]/4=(n-3)k² gamma.
Thus the condition recovers exactly the product theorem: gamma Einstein with this normalization, and ell=epsilon(5-n)k² e^(-4kv). For n=4,k=1, Ric_F/F²=+e^(-4v) for positive signature and -e^(-4v) for Lorentzian alpha; the latter gives Ric_L/L=+e^(-4v) under L=-F². The positive definite example has a single excluded ray. No full slit claim.

This is an independent literature-based tensor derivation of the earlier spray result, not a novelty claim for Tang–Yu's curvature criterion. No computer algebra or Lean verification was run for this note. Further work: inspect later singular Randers literature for possible priority, and investigate broader parabolic data with c=0 or c varying. 
