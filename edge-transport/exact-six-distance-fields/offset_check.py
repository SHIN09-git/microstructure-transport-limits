from fractions import Fraction as F
assert 13*F(99,101)**5 > 11
pl,pu=F(314159,100000),F(314160,100000)
assert F(4,3)*pu*F(49,100)**3 < F(1,2) < F(4,3)*pl*F(99,200)**3
assert F(1475,1000000) > 13*F(2222,100)*F(1,200000)
print("Exact rational checks: sphere-volume bracket; nominal >13 survives one-percent mapping distortion as >11.")
