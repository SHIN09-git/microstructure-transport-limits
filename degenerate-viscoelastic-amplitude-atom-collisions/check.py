from fractions import Fraction as F
x=-F(1)
N=lambda s:(1+F(1,2))*s+2
D=lambda s:(1+F(3,2))*s+2
resinner=N(x)*D(x)/(2*(x+2))
resouter=2*(-1)*resinner/(-1+resinner)
assert resinner==-F(1,8) and resouter==-F(2,9)
for s in (F(0),F(1,5),F(2),F(8)):
    a=1+s/(s+1); b=1+F(1,2)*s/(s+2); c=1+F(3,2)*s/(s+2)
    inner=N(s)*D(s)/(2*(s+2)*(s+1))
    assert inner==2/(1/b+1/c)
    assert 2/(1/a+1/inner)==1/(F(1,2)/a+F(1,4)/b+F(1,4)/c)
print("degenerate intrinsic rate retained mass 0, collided effective mass 2/9")
