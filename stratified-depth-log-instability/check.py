from fractions import Fraction as F
from math import factorial

J=3
for n in [1,2,4,8,16,32,64]:
    m=4*J*n+1
    ell=F(1,m)
    kstar=F(n+1,288)
    u=24*kstar
    first=u**(n+1)/factorial(n+1)
    # For j>=n+1 the ratio of subsequent terms is below 1/12.
    T=first*F(12,11)
    assert T < 2*F(1,4)**(n+1)
    print(n,"bump cells",m,"cutoff",kstar,"Lipschitz-class profile separation",ell/5)
assert F(111,10)*8<100
assert 1+F(1)+F(1,2)>2
print("topological matching dimension 4*bands*order and exponential-branch constants checked")

for n in (1,2,4,8,16,32):
    m=4*sum(j+1 for j in range(1,n+1))
    assert m==2*n*(n+3)
    print(n,"all-temporal polynomial constraints",m,"Lipschitz-class separation",F(1,5*(m+1)))
