from fractions import Fraction as F
from itertools import product
L=8
sites=list(product(range(L),repeat=3))
A={p for p in sites if 0 in p}
assert len(A)==169
A.update([p for p in sites if p not in A][:87])
B=set(sites)-A
assert len(A)==len(B)==256
for p in sites:
    if 0 in p: assert p in A and p not in B
for v in sites:
    def corr(S):
        return sum(tuple((a+x)%L for a,x in zip(p,v)) in S for p in S)
    assert corr(A)==corr(B)
print('256/256 active macrocells, all 512 discrete periodic covariance counts match')
a=F(1,3)
for n in (32,64,96):
    # distances in units of one macrocell; center offset numerator over 2n
    limit=4*(a*n+2)**2
    m=sum(sum((2*j+1-n)**2 for j in p)>limit for p in product(range(n),repeat=3))
    theta3=2*(a*n)**3/m
    assert F(43,100)**3<theta3<F(49,100)**3<F(1,2)**3
    print('subdivisions',n,'fine sites per active cell',m,'equal-volume radius^3 / pitch^3',theta3)
