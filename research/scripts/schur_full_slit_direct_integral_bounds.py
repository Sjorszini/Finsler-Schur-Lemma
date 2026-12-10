"""Rational bounds for the dimension-three direct integral contraction."""
from fractions import Fraction as F
from math import comb, factorial
prims=[(0,0,0,0),(0,0,1,0),(0,0,0,1),(0,1,0,2),(0,1,1,1),(1,1,0,2),(1,1,1,1),(1,1,2,0)]
Z=[(0,0,0,0),(1,0,1,0),(1,0,0,1),(0,1,1,0),(0,1,0,1),(1,1,2,0),(1,1,1,1),(1,1,0,2)]
def ub(op):
    a,b,c,d=op; E=a+b-c-d
    assert E>=-1 and max(a-1,0)+max(b-2,0)<=E+1,op
    return F(10)**(c-a-1)*F((a+1)**a*max(b,1)**b*2**max(b-2,0),4)
bounds=[];ops=set()
for a,b,c,d in prims:
    v=0
    for aa,bb,cc,dd in Z:
        for i in range(min(cc,a)+1):
            for j in range(min(dd,b)+1):
                op=(aa+a-i,bb+b-j,c+cc-i,d+dd-j);ops.add(op)
                v+=comb(cc,i)*comb(dd,j)*(factorial(a)//factorial(a-i))*(factorial(b)//factorial(b-j))*ub(op)
    bounds.append(v)
assert len(ops)==46
assert bounds==[F('0.91'),F('9.1'),F('0.91'),F('3.49'),F('34.9'),F('1.813'),F('18.13'),F('181.3')]
print('primitive bounds:',bounds)
rho=F(1,10000);f=1+F('0.91')*rho;ell=F('10.01')*rho
Tdiff=F('0.91')*rho+F('3.3')*ell+2*(F('1.813')+2*F('18.13')+F('181.3'))*rho
Ddiff=Tdiff+F('0.91')*rho*(1+Tdiff)+F('2.52')*ell**2
B0=(f*(2*F('0.91')+4*F('9.1')+4*(F('3.49')+F('34.9')))*rho+F('4.2')*ell*F('0.91')*rho)/(4*(1-Ddiff))
A0=(F('0.91')*rho/2+F('1.2')*ell*B0)/(1-F('0.91')*rho)
M=F(1,5);P=A0+B0
assert 20*P+28*P**2<M
print('complex curvature norm bound',float(20*P+28*P**2),' <',float(M))
delta=F(1,10**9);epsilon=delta/5;Q=F(32,100)
map_ratio=Q+F('1.1')*epsilon*(1+delta)/delta+M*delta/rho**2/(1-delta/rho)
lip=Q+F('1.1')*epsilon+4*M*delta/rho**2/(1-2*delta/rho)
assert map_ratio<F('0.561') and lip<F('0.401')
print('map ratio',float(map_ratio),'Lipschitz bound',float(lip))
print('radius for lambda=u',float(epsilon)**.25/4)
