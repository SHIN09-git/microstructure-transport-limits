from fractions import Fraction as F
rho=F(1,20)
M=F(20)
h=F(1,1000)
H=F(0)
eps=F(1,10**6)
D=H+eps+M*h*h/2
E=F(3011,100000)
assert D==F(11,10**6) and E>2*D/rho
assert (E-2*D/rho)**2>4*M*D
L=(1-E)**2/(1+E)
U=(1+E)**2/(1-E)
assert L>F("0.913") and U<F("1.095") and U/L<F("1.2")
print("height bound",D,"derivative upper",E)
print("strict tensor factors",L,U,"ratio",U/L)
print("decimal",float(L),float(U),float(U/L))
