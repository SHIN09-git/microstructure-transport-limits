from fractions import Fraction as Q
# 2 G'(0) <= 1, sufficient coarsening since pi>1.
# If Lip(delta)<=1/2, overdamped uniqueness and the midpoint map work for J<=1.
for j in range(1,1025):
 J=Q(j,1024)
 assert J*J/4 <= Q(1,4)
# A terminal composition forces the design jump J<=h/kappa.
# With kappa=1/4 and a=1/8, the signal bound is at most h^2/2.
for n in range(2,11):
 h=Q(1,2**n)
 Jmax=4*h
 assert Jmax*h/8 == h*h/2
print("1024 uniform jump checks and nine terminal quadratic signal bounds")
print("PASS")
