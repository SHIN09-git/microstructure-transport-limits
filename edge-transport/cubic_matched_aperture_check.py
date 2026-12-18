"""Exact scaling symmetry for the perturbative cut and volume terms."""
from fractions import Fraction as F
from math import comb
coeff=[(-1)**j*comb(3,j) for j in range(4)]  # test bump (1-u²)^3
mom1=sum(F(2*c,2*j+1) for j,c in enumerate(coeff))
mom2=sum(F(2*c*d,2*(i+j)+1) for i,c in enumerate(coeff) for j,d in enumerate(coeff))
r,w,t,R=F(1,256),F(1,10),F(1,17),F(1,2)
J1=2*w*t*mom1
J2=2*w*(2*R*t*mom1+t*t*mom2)
for axis in "xyz":
    print(axis,"change in low cut area",-4*r*r*J1,"high-volume change divided by pi",r**3*J2)
assert 3*r**3*J2>0 and 4*r*r*J1>0
