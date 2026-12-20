from fractions import Fraction as F
weights=[F(1,3),F(2,3)]
fractions=[F(1,5),F(4,5)]
def H(x,t): return x/(x+(1-x)*t)
def A(x,t): return 1+(x-1)*t
def K(x): return sum(p*H(x,t) for p,t in zip(weights,fractions))
for x in [F(1,12),F(2),F(30)]:
    a=K(x)
    b=1/sum(p/A(x,t) for p,t in zip(weights,fractions))
    assert b==1/K(1/x)
    assert a*b==K(x)/K(1/x)
    print(x,a,b,a*b)
def T(m,v):
    a,b=1,v
    for _ in range(m):
        a,b=b,2*v*b-a
    return a
a,b=F(1,16),F(1,4)
xi=lambda v:(2*v-a-b)/(b-a)
C=(2+a+b)/(b-a); S=2*C+1
for m in [1,2,4,8]:
    P0=T(m,xi(F(0)))/S**m
    imbalance=F(1,4)/S**m
    eps=2*imbalance/P0
    assert abs(eps)<=F(1,2)
    assert eps*P0/2==imbalance
print("directional reciprocal and even-polynomial calibration checks pass")
