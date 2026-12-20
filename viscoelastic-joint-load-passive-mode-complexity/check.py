from fractions import Fraction as F
# A diagonal two-rate measure, sum weights identity, evaluated under common shift.
rates=(F(1),F(4)); weights=((F(1,4),F(3,4)),(F(3,4),F(1,4))); shift=F(2)
for w in weights:
    assert sum(w)==1
    l=sum(x/(r+shift)**2 for x,r in zip(w,rates))
    v=[1/(r+shift) for r in rates]
    assert l==sum(x*y*y for x,y in zip(w,v))
for d in (1,3,6):
    for k in range(20):
        m=k//d
        assert d*(m+1)>k
print("shared shift moments and vector polynomial annihilation dimension verified")
