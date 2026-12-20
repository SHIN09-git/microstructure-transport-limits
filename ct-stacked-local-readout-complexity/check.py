from itertools import product
from math import comb
from fractions import Fraction as F
from random import Random
rng=Random(6204)
total=0
for n in range(1,13):
    w=[F(rng.randrange(4,25),4) for j in range(n)]
    sums=sorted(sum(a*b for a,b in zip(w,z)) for z in product((-1,1),repeat=n))
    left=0;best=0
    for right,v in enumerate(sums):
        while v-sums[left]>=2: left+=1
        best=max(best,right-left+1)
    assert best<=comb(n,n//2)
    total+=len(sums)
print('exact unequal-weight sign-sum checks',total)
# Local predictor linear correction: tangent and mixed loads can be
# reconstructed by jointly querying the same six energy functionals.
M=[[F(12,11),F(3,7),-F(2,5)],[F(3,7),F(21,17),F(4,9)],[-F(2,5),F(4,9),F(18,13)]]
def E(v):return sum(v[i]*M[i][j]*v[j] for i in range(3) for j in range(3))
ei=[[int(i==j) for j in range(3)] for i in range(3)]
for i in range(3):
    for j in range(i+1,3):
        h=[a+b for a,b in zip(ei[i],ei[j])]
        assert (E(h)-E(ei[i])-E(ei[j]))/2==M[i][j]
print('matrix reconstruction: six common-point energies')
print('PASS')
