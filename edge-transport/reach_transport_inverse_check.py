from fractions import Fraction as F
pi0=F("3.1415926");pi1=F("3.1415927")
atan=lambda q,n:sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
assert pi0<16*atan(5,20)-4*atan(239,21)<16*atan(5,21)-4*atan(239,20)<pi1
r=F(".05");R0=F(".2");D=F(1,10**12); b=F(".000004")
assert 12*D < 5*pi0*r*b*b and D<pi0*r**3/200 and b/r<F(1,5)
x=b/R0
L=(1-2*x)*(1-x)/(1+x)
U=(1+x)**2/(1-2*x)
assert 0<x<F(1,20) and L<U
assert F(1,4)*F(5,4)**2*12/(5*pi0)<1 # 5/4 sqrt(12/(5 pi)) < 2
assert F(2)/(1-F(1,10))+1/(1-F(1,20))+1<5
assert U/L<F("1.00017")
# Endpoint comparisons used for all three energy eigenvalues.
assert L < (1-x)**2/(1+2*x)
assert U > (1+2*x)*(1+x)/(1-x)
print("certified band upper",float(b),"dimensionless offset",float(x))
print("verified tensor factors",float(L),float(U),"width",float(U/L))
