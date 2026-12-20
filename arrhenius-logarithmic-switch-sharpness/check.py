from fractions import Fraction as F
def T(m,x):
    p,q=1,x
    for _ in range(m):
        p,q=q,2*x*q-p
    return p
a,b=F(1,4),F(1,2)
C=F(11); S=2*C+1
xi=lambda z:(2*z-a-b)/(b-a)
assert (2+abs(a+b))/(b-a)==C
for m in [1,2,4,8,12]:
    delta=F(1,4*S**m)
    P0=T(m,xi(F(0)))/S**m
    assert abs(P0)>=F(1,S**m)
    epsilon=2*delta/P0
    assert abs(epsilon)<=F(1,2)
    assert epsilon*P0/2==delta
    f=(1+delta)/2
    assert 2*f-1==delta
    assert T(m,1)==1 and T(m,-1)==(-1)**m
    print(m,delta,epsilon)
print("prescribed volume construction: exact checks pass")
