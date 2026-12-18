"""Exact arithmetic check of an admissible oblique Fourier datum."""
from fractions import Fraction as F
eta = F(1, 100)
p, beta = F(1, 2), F(1, 8)
# theta = p + 2 beta cos, so theta in [1/4,3/4] and raw vector is feasible
assert 0 < p-2*beta < p+2*beta < 1
A, H = eta+(1-eta)*p, 1/(1/eta-(1/eta-1)*p)
t_u = (1-eta)*beta
t_l = H*(1-eta)*beta
lo = H + 2*H*t_l*(1/eta-1)*beta - t_l*t_l/eta
hi = A - 2*t_u*(1-eta)*beta + t_u*t_u
assert H < lo < hi < A
print("Fourier datum:", p, beta)
print("Reuss:", H, "certified lower:", lo)
print("Voigt:", A, "certified upper:", hi)
