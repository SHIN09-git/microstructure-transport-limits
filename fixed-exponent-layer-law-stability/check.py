from math import comb, factorial, prod
from fractions import Fraction as F

for p,r in ((F(3),1),(F(4,3),3),(F(19,11),22)):
    for j in range(1,25):
        k=r*j
        b=(2-p)*F(2*k+1,2)
        c=abs(prod(b-i for i in range(k))/F(factorial(k)*(2*k+1)))
        if p > 2:
            assert c >= F(1,2*k*(2*k+1))
        else:
            assert c >= F(1,r*4**(k-1)*(2*k+1))
print('exponential lower bound for selected nonzero inverse factors passed')
for k in range(2,20):
    z=[1+F(j,k) for j in range(k+1)]
    a=[(-1)**j*comb(k,j) for j in range(k+1)]
    for degree in range(k):
        assert sum(c*x**degree for c,x in zip(a,z))==0
    assert sum(c*x**k for c,x in zip(a,z)) != 0
print('signed finite differences annihilate all lower moments exactly')
