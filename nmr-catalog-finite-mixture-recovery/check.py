from fractions import Fraction as F
from itertools import combinations
def det(A):
 if len(A)==1:return A[0][0]
 return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in A[1:]]) for j,x in enumerate(A[0]) if x)
grid=[F(1,7),F(2,7),F(3,7),F(4,7),F(5,7),F(6,7)]
for p in range(1,5):
 for x in combinations(grid,p):
    assert det([[t**j for t in x] for j in range(p)])!=0
print('exact finite catalog all-subset normalized-row rank illustration: PASS')
