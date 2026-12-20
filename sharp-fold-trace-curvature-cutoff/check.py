from fractions import Fraction as Q
for n in (2,3,11,100,1000):
    kappa=Q(1,n**3)
    inner=Q(1,n)
    assert kappa/inner**3==1
    for e in (Q(1,17),Q(1,91),Q(1,123)):
        assert e*kappa/inner**3==e
for b in (Q(1,3),Q(1),Q(5),Q(19)):
    for q in (Q(1),Q(3,2),Q(4),Q(25)):
        d=3*b/(q+3*b)
        assert q*d*d/3+b*(1-d)**2==b/(1+3*b/q)
print("Exact third-power cutoff and limiting coefficient algebra: PASS")
for n in (10,25,100):
    kap=Q(1,n**3)
    low=sum(1/(j+kap*j**4) for j in range(1,n+1))
    assert sum(Q(1,2*j) for j in range(1,n+1))<=low<=sum(Q(1,j) for j in range(1,n+1))
print("Exact cutoff harmonic-sum comparison: PASS")
