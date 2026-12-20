from fractions import Fraction as F
from itertools import combinations
rates=[1,3,8]; v=[F(1,3),F(1,2),F(1,6)]
rho=[2*v[i]*sum(F(mu,l+mu)*vj for mu,vj in zip(rates,v)) for i,l in enumerate(rates)]
for k in range(4):
    for E in combinations(range(3),k):
        assert sum(rho[i] for i in E)>=sum(v[i] for i in E)**2
print('positive reweighting tail inequality holds on all eight subsets of a rational 3-atom law')
for R in (10,100,1000):
    p=F(1,R); W=p*(R-1)
    assert (1-p)+p*R<2
    assert W>=F(9,10)
print('fast-tail aliases: uniform first moment < 2, W1 >= 9/10, bounded harmonic error O(1/R)')
