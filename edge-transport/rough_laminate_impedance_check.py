"""Exact two-interface Schur complement with rational hyperbolic surrogates."""
from fractions import Fraction as F
for a,b in ((F(1,4), F(1,7)),(F(1,8),F(1,8))):
    # For z=e^-length, coth=(1+z²)/(1-z²), csch=2z/(1-z²).
    coth=lambda z:(1+z*z)/(1-z*z)
    csch=lambda z:2*z/(1-z*z)
    for eta in (F(1,1000),F(1,2),F(3)):
        C=coth(a)+eta*coth(b)
        S=csch(a)+eta*csch(b)
        D=C-S*S/C
        z=S/C
        assert D==C*(1+z*z)-2*S*z and D>0
        assert min(1/coth(a),1/coth(b))*(1+eta)<=D
        assert D<=max(coth(a),coth(b))*(1+eta)
        print(a,b,eta,"normalized impedance",D/(1+eta))
