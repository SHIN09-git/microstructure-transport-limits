from fractions import Fraction as Q
from math import comb
funk=[(-1)**j*Q(comb(2*j,j),4**j) for j in range(6)]
assert funk[:4]==[1,Q(-1,2),Q(3,8),Q(-5,16)]
mu,L,tau,C=Q(1),Q(3),Q(1,10),Q(5,2)
normal_inverse=1/(tau*L)-C/(tau*L*L*(tau+C/L))
assert 1/normal_inverse==tau*L+C==Q(14,5)
print("normalized even Funk eigenvalues:",*funk)
print("straight normal spring:",1/normal_inverse)
