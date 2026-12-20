from fractions import Fraction as F
lam=[F(1,2),F(3,2),F(4)]
mu=[F(1,50),F(1,7),F(2,11)]
moms=lambda j:sum(m*x**j for x,m in zip(lam,mu))
inv1=sum(m/(1+x) for x,m in zip(lam,mu))
for k in range(1,10):
    poly=sum((-1)**j*moms(k-2-j) for j in range(k-1))
    exact=sum(m*x**(k-1)/(1+x) for x,m in zip(lam,mu))
    assert exact==poly+(-1)**(k-1)*inv1
n0=sum(m/(x*(1+x)) for x,m in zip(lam,mu))
assert n0==sum(m/x for x,m in zip(lam,mu))-inv1
print("slow moment access from static resolvent plus polynomial powers verified through order 9")
