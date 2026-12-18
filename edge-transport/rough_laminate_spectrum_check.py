"""Exact normalized Fourier sums and transmission factors for a cosine."""
from fractions import Fraction as F
modes=[((-1,0),F(1,2)),((1,0),F(1,2))]
# Sums below are divided by pi.
normal=sum(2*abs(m[0])*c*c for m,c in modes)
parallel=sum(2*m[0]*m[0]/abs(m[0])*c*c for m,c in modes)
perp=sum(2*m[1]*m[1]/abs(m[0])*c*c for m,c in modes)
assert (normal,parallel,perp)==(1,1,0)
for k in (2,1000,10**6):
    eta=F(1,k)
    H=2*eta/(1+eta)
    tangent=(1-eta)**2/(1+eta)
    normal_relative=H*(1-eta)**2/(eta*(1+eta))
    assert normal_relative==2*(1-eta)**2/(1+eta)**2
    print(k,"tangent factor / pi",tangent,"normal relative factor / pi",normal_relative)
