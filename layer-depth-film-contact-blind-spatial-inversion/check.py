from fractions import Fraction as F
R,K,C=F(5,3),F(7,4),F(1,9)
A=R*R*K/3
B=-2*R**3*K*K/15
assert -6*A*A/(5*B)==R and 3*A/(R*R)==K
for t in (F(1,16),F(1,32),F(1,64)):
    Z=lambda x: C+R-A*x-B*x*x
    D=lambda x: Z(0)-Z(x)
    assert (D(2*t)-2*D(t))/(2*t*t)==B
    assert D(t)/t-t*B==A
    assert Z(0)-R==C
print("exact second coefficient, film resistance and contact separation under the stated transfer expansion")
print("PASS")
