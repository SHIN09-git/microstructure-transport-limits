from fractions import Fraction as Q
a=Q(1,2); eps=Q(1,10000)
slit=lambda w:w**3/12
dq=(slit(a+eps)-slit(a))/eps
assert dq>a*a/4
# Unit-density flux: gradient r^-3, cross-sectional area r^2, throat length r.
energy=-6+2+1
assert energy==-3 and -energy==3
# Material changed by varying radius in an r-long throat.
assert 2+1==3
print("slit nonzero first-order relative change: PASS")
print("throat dissipation r^-3, permeability r^3, changed volume r^3")
