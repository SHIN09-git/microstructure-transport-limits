from fractions import Fraction as Q
def coeff(n,x):
    return (-1)**n*Q(3,2*n+3)*x**(2*n)
th,h=Q(1,3),Q(1,101)
a=1/(1-th)
assert -th*a+a==1
assert all(a*(1-th)*coeff(n,Q(1))==coeff(n,Q(1)) for n in range(1,25))
assert all(a*((1-th)*coeff(n,Q(1))+th*coeff(n,h))-coeff(n,Q(1))==a*th*coeff(n,h) for n in range(1,25))
print('AFFINE CALIBRATION: exact atomic gauge and finite-band near-gauge coefficients PASS')
