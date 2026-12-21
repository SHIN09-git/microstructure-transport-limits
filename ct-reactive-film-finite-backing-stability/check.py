"""Exact algebra checks for finite backing and its absorbing-endpoint singularity."""
from fractions import Fraction as F
p,q=F(2),F(5,2)
def log_difference_coeff(j):
    return 2*(q**(2*j)-p**(2*j))/(2*j+1)
assert log_difference_coeff(0)==0
assert log_difference_coeff(1)==F(3,2)
assert all(log_difference_coeff(i)>0 for i in range(1,12))
for h in (F(0),F(1),F(2),F(9,4),F(5,2),F(3),F(100)):
    den=(h+p)**2*(h+q)**2
    r=lambda d:(h-d)/(h+d)
    d1,d2=2*p/(h+p)**2,2*q/(h+q)**2
    assert d1*(-q*r(q))-d2*(-p*r(p))==2*p*q*(q*q-p*p)/den
print("two-mode Jacobian is strictly positive at every finite nonnegative backing")
print("absorbing-endpoint log-difference starts at cubic order, exact toy coefficient 3/2")
print("all higher odd-power coefficients of the near-absorbing contrast are positive")

for D in (F(1),F(3,2),F(9)):
    for u in (F(1,100),F(1,4),F(1),F(10)):
        fu=(2*D*(1-D*u)/(1+D*u)-2*D/(1+D*u)**2)/(3*u*u)
        assert fu==F(-2,3)*D**3/(1+D*u)**2
print("compensated thickness derivative in u^3 has a bounded rational coefficient at perfect absorption")
