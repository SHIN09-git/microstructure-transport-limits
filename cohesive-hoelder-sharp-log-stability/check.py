from fractions import Fraction as F
from math import comb
for m in range(1,12):
    p=m+2
    n=4*p
    E={2*(p-j): F((-1)**(p+j)*comb(2*p,j),4**p) for j in range(2*p+1)}
    assert sum(E.values())==0
    assert sum(q*((-1)**(k//2)) for k,q in E.items())==1
    assert sum(k*q for k,q in E.items())==0
    assert all(n+k>0 and (n+k)%2==0 for k in E)
    lead={n+k:(n+k)*q for k,q in E.items()}
    assert sum(lead.values())==0
    assert sum(q*((-1)**(k//2)) for k,q in lead.items())==n*((-1)**(n//2))
    # Replace |D| with a positive rational perturbation, then exactly remove its endpoint defect.
    ell=lambda k:k+F(1,2**k)
    defect=sum(ell(n+k)*q for k,q in E.items())
    corr=-defect/(ell(n)-ell(n+2))
    E[0]+=corr
    E[2]-=corr
    assert sum(E.values())==sum(ell(n+k)*q for k,q in E.items())==0
print("finite high-frequency band, leading multiplier, and exact two-endpoint correction")
print("PASS")
