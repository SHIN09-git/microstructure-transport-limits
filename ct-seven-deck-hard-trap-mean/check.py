"""An exact positive local eight-center Green-path coefficient."""
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
n=8
@lru_cache(None)
def end(mask,j):
    if mask==(1<<j):return F(1)
    return sum(end(mask^(1<<j),i)/abs(i-j) for i in range(n)
               if i!=j and (mask>>i&1))
p=sum(end((1<<n)-1,j) for j in range(n))
assert p>2 # two monotone walks already contribute 2
def mask(c,i,j,k):
    val=((i%2,i%3),(j%2,j%3),(k%2,k%3),((i+j+k+c)%2,i%5))
    return sum(((r==0)<<(2*a))|(((r==0 and e==0)or(r==1 and e==1))<<(2*a+1))
               for a,(e,r) in enumerate(val))
cells=list(product(range(30),range(6),range(6)))
m=[[mask(c,*u) for u in cells] for c in (0,1)]
assert [t.count(255) for t in m]==[1,0]
assert [sum(i.bit_count() for i in t) for t in m]==[2592,2592]
print("ordered local eight-center Newton weight:",p)
print("A=1 and B=0 full cells; 2592 varied traps each")
print("eight distinct absorbing surfaces use eight self inverses; nonmatched volume source terms require at least eps^10")
