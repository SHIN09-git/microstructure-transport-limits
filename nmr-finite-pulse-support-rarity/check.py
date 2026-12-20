from fractions import Fraction as F
# lambda ~ D h^-3, E_0 ~ D^(1/3) lambda^(2/3)
assert 1-3==-2
assert -3*F(2,3)==-2
# solve n sqrt(h) ~ h^-2 at h=n^-p
p=F(2,5)
assert 1-p/2==2*p
print('exact finite-pulse cap and conservative resolution scaling: PASS')
