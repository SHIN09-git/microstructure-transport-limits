from fractions import Fraction as F
from itertools import permutations
def row(t): return (1,3*t,-3*t*t,-5*t**3)
def dr(t): return (0,3,-6*t,-15*t*t)
def dd(t): return (0,0,-6,-30*t)
def ddd(t): return (0,0,0,-30)
def prod(xs):
    p=1
    for x in xs: p*=x
    return p
def det(A):
    return sum((-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))*prod(A[i][j] for i,j in enumerate(p)) for p in permutations(range(4)))
a,b,c,d=map(F,('-0.3','-0.1','0.1','0.3'))
dets=[det([f(F(0)) for f in (row,dr,dd,ddd)]),det([row(b),dr(b),row(c),dr(c)]),det([row(x) for x in (a,b,c,d)])]
assert dets==[540,F(9,125),F(108,3125)],dets
print('one, two and four centers: exact nonzero determinants',*(str(x) for x in dets))
