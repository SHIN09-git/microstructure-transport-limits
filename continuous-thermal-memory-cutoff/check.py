from fractions import Fraction as F
# A single exponential r0=1, C=1, q=1/2 above the exact q*=1/4.
x=F(9,10); q=F(1,2); C=F(1)
K=lambda n: (1-x)**(-n-1)
D0=q*K(0)-x
assert D0==F(41,10)>C*(1-x)
for n in range(1,12):
    assert K(n)==K(0)/(1-x)**n
# For any hypothetical T, positive coefficients enforce T_n/T_0 <= (C/D0)^n,
# while T_n>=Z(-x)^2*K_n and T_0=Z(-x)^2*K_0.
for n in range(1,12):
    assert (C/D0)**n < K(n)/K(0)
print("memory rate 1, q=1/2: nonnegative Taylor cap has radius >=41/10")
print("constitutive coefficients enforce radius <=1/10; exact contradiction")
