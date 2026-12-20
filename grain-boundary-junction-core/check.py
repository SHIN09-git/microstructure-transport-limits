from fractions import Fraction as F
D=[[int(i==j)-int((i-1)%3==j) for j in range(3)] for i in range(3)]
for i in range(3):
    for j in range(3):
        assert sum(D[i][l]*D[j][l] for l in range(3))==3*(i==j)-1
# k=lambda=1: sqrt(3)/(1+sqrt(3))=(3-sqrt(3))/2.
lo,hi=F(6339,10000),F(6340,10000)
assert (3-2*hi)**2<3<(3-2*lo)**2
glo,ghi=F(1732,1000),F(1733,1000)
assert glo*glo<3<ghi*ghi
print("D D^T = 3 I - ones(3,3)")
print("finite/ideal coefficient in (0.6339, 0.6340)")
for lam in [F(1,1000),F(1),F(1000)]:
    f=lambda g:lam*g/(1+lam*g)
    print(lam, f(glo), f(ghi))
