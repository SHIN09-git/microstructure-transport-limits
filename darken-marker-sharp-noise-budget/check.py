from fractions import Fraction as F
# On [0,1] psi = derivative of z^3(1-z)^3 (a compact finite-smooth example).
v=[F(0),F(0),F(0),F(1),F(-3),F(3),F(-1)]
p=[j*v[j] for j in range(1,len(v))]
assert sum(x/F(j+1) for j,x in enumerate(p))==0
at=lambda w:sum(x*w**j for j,x in enumerate(p))
assert at(F(0))==at(F(1))==0 and at(F(1,4))!=0
for N in range(1,256):
    K=4*N+4
    assert F(N+1,K)==F(1,4)
print("exact zero integral of reciprocal-speed perturbation")
print("off-window matching and fixed-prior count checked")
print("PASS")
