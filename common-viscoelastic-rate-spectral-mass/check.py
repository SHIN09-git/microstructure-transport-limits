from fractions import Fraction as F
for s in (F(0),F(1,10),F(1),F(10)):
    t=s/(s+1)
    series=2/(1/(1+t)+1/(1+3*t))
    spectral=1+F(3,2)*s/(s+1)+F(1,6)*s/(s+F(1,3))
    assert series==spectral
assert F(8,3)-1-F(3,2)==F(1,6)
print("laminate exact identity: intrinsic mass 3/2, slower mass 1/6 at rate 1/3")
