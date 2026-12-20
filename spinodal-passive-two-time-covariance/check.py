from fractions import Fraction as Q
phi=[Q(2,3),Q(3,4),Q(4,5)]
z=[Q(1,3),Q(2,5),Q(1,7)]
v=[Q(3,2)]
for a,b in zip(phi,z): v.append(a*a*v[-1]+b)
noise=[Q(1,7),Q(2,7),Q(3,7),Q(4,7)]
from math import prod
def C(i,j):
    if i==j:return v[i]+noise[i]
    if i<j:return C(j,i)
    return prod(phi[j:i])*v[j]
p=C(2,0)/C(1,0)
V1=C(2,1)*C(1,0)/C(2,0)
V2=C(3,2)*C(2,1)/C(3,1)
assert p==phi[1] and V1==v[1] and V2==v[2]
assert C(1,1)-V1==noise[1] and C(2,2)-V2==noise[2]
assert V2-p*p*V1==z[1]
assert C(3,0)*C(2,1)==C(3,1)*C(2,0)
assert C(2,0)**2/C(1,0)**2==p**2
print("exact four-frame covariance, innovation sum and intensity-ratio law: PASS")
