from fractions import Fraction as F
for y in [F(2),F(3),F(6)]:
    for w in [F(1,100),F(1,80)]:
        g,h=F(1,5),F(-2,7)
        f=lambda q:-2*q/(y*(y-2*w*q))
        assert f(g)-f(h)==-2*(g-h)/(y*y*(1-2*w*g/y)*(1-2*w*h/y))
        assert 1/(y-2*w*g)-1/y==2*w*g/(y*(y-2*w*g))
print("two-model exact reciprocal velocity and weighted-position derivative identities")
print("PASS")
