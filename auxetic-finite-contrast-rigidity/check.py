from fractions import Fraction as F
for d in [2,3,5]:
    for kappa in [F(1),F(3),F(99)]:
        opt=F(d)/(kappa+d-1)
        a=kappa; c=F(1)
        assert c/(a/d+c*(1-F(1,d)))==opt
        a=(1+kappa)/2; c=(1+kappa)/2
        measured=F(d)*c/(a+(d-1)*c)
        eps=measured-opt
        assert measured>=opt
        assert kappa*(c-1)+(kappa-a)<=kappa*(kappa+d-1)*eps
    print(d,"required condition for 0.01",d*100-d+1)
assert F(3,298+2)==F(1,100)
assert F(3,297+2)>F(1,100)
print("scalar optimum and averaging bounds verified")
