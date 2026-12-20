from fractions import Fraction as F
for a,l in [(F(1),F(1)),(F(3,7),F(5,11)),(F(1,1024),F(7,3))]:
    B=a+2*l
    drops=[l/B,a/B,l/B]
    assert sum(drops)==1
    actual=sum(x*x/r for x,r in zip(drops,[l,a,l]))
    assert actual==1/B
    moved=drops[:]
    moved[0]+=F(1,31)
    moved[2]-=F(1,31)
    assert sum(x*x/r for x,r in zip(moved,[l,a,l]))>actual
    print("series",a,l,actual)
for e in [F(1,1024),F(1,4)]:
    for l in [e/9,e,9*e]:
        r=(e/l)*min(F(1),l/e)**2
        assert r<=1
print("transition exchange upper bound verified")
