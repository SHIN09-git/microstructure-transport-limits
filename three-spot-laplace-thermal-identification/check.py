from fractions import Fraction as F
b1,b2,b3=map(F,(1,4,9))
lims=((1/b2-1/b3)/(1/b1-1/b2),F(3-2,2-1))
assert lims==(F(5,27),F(1))
assert lims[0]<lims[1]
print("three-spot ratio for sizes 1,4,9: strictly ranges between 5/27 and 1")
