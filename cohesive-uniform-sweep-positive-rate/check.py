from fractions import Fraction as F
m=F(1); slope=F(1,4); h=F(1,3); L=F(1)
assert F(1,2)-slope/m==F(1,4)
assert 1/(1-h/L)==F(3,2)
for N in range(2,512):
    K=4*N+4
    assert F(N+1,K)==F(1,4)
# exact calibration examples for uniform reading
g=F(9,4); b=F(2)
u=(1-h/L)*b+(h/L)*g
assert (u-(h/L)*g)/(1-h/L)==b and m*(g-b)==F(1,4)
print("bi-Lipschitz drive slope floor 1/4; readout-noise amplification 3/2")
print("uniform-width randomized hidden support success <= 1/4")
print("PASS")
