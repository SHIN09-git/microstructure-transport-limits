
from fractions import Fraction as F
from math import pi, sqrt
for m in [8,32,128]:
    n=m*m; d=F(1,4*n); eps=F(1,m)
    assert 2*n*d==F(1,2)
    assert (1-2*eps)/2+eps==F(1,2) # equal disks add/remove the same volume
    assert d*d/3*16*m**3==F(1,3*m) # times pi^4: squared correction bound
for fp in [F(-5,3),F(0),F(8,7)]:
    A=fp/(1+fp**2)
    assert A*A+(1-A*fp)**2==1/(1+fp**2)
print("stripe fraction one half, equal connector volumes, exact bulk cancellation")
print("core upper: (1+pi^4/(3*m))/sqrt(1+4*pi^2*m) before multiplying pore fraction")
for m in [32,128,512]:
    bnd=(1+pi**4/(3*m))/sqrt(1+4*pi*pi*m)
    print(f"m={m}: core upper factor = {bnd:.6f}")
print("positive K for each fixed m, while sup displacement and estimated K both vanish")
