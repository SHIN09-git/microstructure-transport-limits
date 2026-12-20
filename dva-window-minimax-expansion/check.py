from fractions import Fraction as F
from itertools import permutations
V2=(0,2,1,0); V3=(1,0,0,3); V4=(0,4,1,0); V5=(0,0,0,5)
W2=(1,0,1,-2); W3=(0,3,0,3)
def prod(xs):
    p=1
    for x in xs: p*=x
    return p
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i in range(len(p)) for j in range(i+1,len(p)))*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(len(A))))
assert det((V2,V3,V4,V5))!=0 and det((V2,W2,V3,W3))!=0
assert all(sum(x*y for x,y in zip(v,(-3,0,0,1)))==0 for v in (V2,V3,V4))
assert all(sum(x*y for x,y in zip(v,(2,0,0,1)))==0 for v in (V2,W2))
print('exact Jacobian determinants',det((V2,V3,V4,V5)),det((V2,W2,V3,W3)))
print('both illustrative lower-jet level sets admit a nonzero electrode-slope tangent')
