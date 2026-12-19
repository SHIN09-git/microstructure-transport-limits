from fractions import Fraction as F
from itertools import product
a=F(1,4); R=F(1,8); d=1-2*a; r=F(1,10**6)
nodes=list(product((0,1), repeat=3))
for axis in range(3):
 other=[i for i in range(3) if i!=axis]
 S=[v[other[0]]==v[other[1]] for v in nodes]
 W=[v[axis]==0 for v in nodes]
 assert sum(S)==sum(W)==4
assert 4*(2*a)**2==1 and 12*r<1 and r<=F(1,64)
patch=2*F(1,100)*2*F(1,10)*R
assert patch==F(1,2000) and 3*R**2/16>patch
pl=F(3); pu=F(22,7)
strong_times_pi=R**2*patch**2/(32*3)
assert strong_times_pi==F(1,24576000000)
weakconst=192*(pu*pu+pu)+16*pu/F(64)
assert weakconst<3000
ratio=strong_times_pi/(pu*3000*r**3)
assert ratio>4000
print("each coordinate: 4 wide plus 4 narrow bonds, inlet area 1")
print("strong lower times pi*N =",strong_times_pi)
print("weak upper coefficient less than 3000")
print("r=1e-6: exact certified ratio exceeds 4000 for any N >= 1")
