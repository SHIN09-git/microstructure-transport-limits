from fractions import Fraction as F
from itertools import combinations
def determinant(M):
    if len(M)==1:return M[0][0]
    return sum((-1)**i*x*determinant([row[:i]+row[i+1:] for row in M[1:]]) for i,x in enumerate(M[0]))
for exponents in ((-1,0,1),(-2,-1,0,1),(-3,-2,-1,0,1,2)):
    n=len(exponents); ct=0
    for z in combinations(range(1,n+5),n):
        M=[[F(v)**j for v in z] for j in exponents]
        ans=determinant(M)
        assert ans>0
        ct+=1
    print(n,ct,'exact positive shifted Vandermonde determinants')
print('PASS')
