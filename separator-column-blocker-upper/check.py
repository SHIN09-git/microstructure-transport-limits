
from fractions import Fraction as F
for beta in [F(1,5),F(1,3),F(1)]:
    for b in map(F,[0,"0.01","0.1","0.3","0.8",1]):
        v=max(F(0),1-b/beta)
        g0=v;g1=v+1/max(b,beta)
        assert (1-b)*g0+b*g1==1
        assert 0<=g0<=1 and 0<=g1<=1+1/beta
        assert (1-b)*g0*g0+b*g1*g1<=1+1/beta
print("column normalization, pore/solid squared-energy budgets: exact")
sigma=F(1);eta=F(1,10000);h=F(1,10);beta=F(1,5);lam=F(1,50)
upper=eta*(1+1/beta)+2*sigma*lam*lam/(h*h)
assert upper==F(403,5000)
print("illustrative all-blocked upper at lambda=.02: exact",upper)
for lam in [F(1,4),F(1,8),F(1,16)]:
    K=lam*lam/(2*(1+lam*lam))
    assert F(1,4)<K/(lam*lam)<F(1,2)
print("tilted stripe corroborates lambda^2 order where a robust blocker is known")
