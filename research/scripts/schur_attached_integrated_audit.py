"""Tests for the integrated h,Z,a iteration in the attached ten-page PDF."""
exec(open(__import__('pathlib').Path(__file__).with_name('schur_scalar_majorant_audit.py')).read().split('# Construct scalar majorant')[0])
Y=R.zero
for _ in range(N):Y=cut(q*(1+q*Y)**2+120*q*Y**2)
def integrated(h,Z,a):
 H=J(h); B=J(Z+a); phi=1+w*H
 aa=cut(P(H)+2*w*B*h-w*H*a)
 ZZ=I3(cut((w+s)*phi**2/2-2*aa-2*P(B)-2*w*B*(B-Z)+s*(Z**2+2*a*Z+(B-Z-a)**2)-4*B*C(Z)))
 hh=-I1(cut(J(ZZ+aa)+P(H)+B*(w*H+2*(s-w)*h+4*C(h))))/2
 return hh,ZZ,aa
import random
random.seed(17)
for test in range(24):
 def signs(b):return R.from_dict({ij:c*random.choice([-1,1]) for ij,c in b.items()})
 hh,zz,aa=integrated(signs(I1(Y)),signs(I3(Y)),signs(Y))
 assert le(hh,I1(Y)) and le(zz,I3(Y)) and le(aa,Y)
print('24 signed coefficient-saturating triples preserve the stronger integrated bounds')
h=Z=a=R.zero
U=V=old_a=R.zero
for n in range(2*N):
 h,Z,a=integrated(h,Z,a)
 U,V,old_a=step(U,V,old_a)
 assert (h,Z,a)==(I1(U),I3(V),old_a)
assert integrated(h,Z,a)==(h,Z,a)
print('Attached iteration conjugate to earlier iteration at every step; stabilized through degree',N)
