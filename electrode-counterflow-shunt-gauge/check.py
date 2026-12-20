from fractions import Fraction as F

# Liouville x in [0,1], rho=1+x/2, t=x+x²/2+x³/12.
rho=lambda x:1+x/2
t=lambda x:x+x*x/2+x**3/12
T=F(19,12)
# dt/dx=rho², dc_total/dx=rho^-2.  Its primitive is x/rho(x).
cap=lambda x:x/rho(x)
assert t(F(1))==T and cap(F(1))==F(2,3)
for x in (F(0),F(1,3),F(2,3),F(1)):
    assert F(1)+x+x*x/4==rho(x)**2
    assert (rho(x)-x/2)/rho(x)**2==1/rho(x)**2
# q=0 original counterflow flux = reciprocal of ∫dt/a = 1/cap(1).
# Weyl representation gives m(0)=1 and M(0)=rho(0)^2+rho(0)rho'(0).
assert 1/cap(F(1))==F(3,2)==1+F(1,2)
# Physical reparameterization x=phi(z), with unit endpoint slopes.
eps=F(1,2)
phi=lambda z:z+eps*z*z*(1-z)**2
der=lambda z:1+2*eps*z*(1-z)*(1-2*z)
assert phi(F(0))==0 and phi(F(1))==1
assert der(F(0))==1 and der(F(1))==1
# |2 z(1-z)(1-2z)| ≤ 1/2.
assert 1-eps/2>0
assert t(phi(F(1,2)))!=t(F(1,2))
assert cap(phi(F(1)))-cap(phi(F(0)))==cap(F(1))
print("V=0, nonconstant shunt: T=19/12, capacitance=2/3, M(0)=3/2")
print("Gauge: fixed endpoint slopes, same capacitance, different physical depth")
