from fractions import Fraction as F
from math import comb
for j in range(1,80):
 p=F((-1)**j*comb(2*j,j),4**j)
 g=(1+2*p)/3
 assert (g==0 if j==1 else g>=F(1,12))
# Distinct affine samples separate a finite polynomial moment system.
def det(A):
 if len(A)==1:return A[0][0]
 return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]) if x)
pts=[F(2,7),F(3,7),F(4,7),F(5,7)]
assert det([[p**j for p in pts] for j in range(len(pts))])>0
print('exact cubic partial-figure multiplier and finite moment sanity checks: PASS')
