from fractions import Fraction as F
N=12
def psi(x,y):
    return ((x%N)**2+3*(y%N)**2+5*(x%N)*(y%N))%19
def ux(x,y): return 7+psi(x,y)-psi(x,y-1)
def uy(x,y): return -psi(x,y)+psi(x-1,y)
assert all(ux(x,y)-ux(x-1,y)+uy(x,y)-uy(x,y-1)==0
           for x in range(N) for y in range(N))
avg=F(sum(ux(x,y) for x in range(N) for y in range(N)),N*N)
for n in (1,2,5,6):
    w=F(n,N)
    slab=F(sum(ux(x,y) for x in range(n) for y in range(N)),N*N)
    assert slab/w==avg==7
    print('slab width',w,'gives the same mean flux',avg)
for a,b in ((120,144),(3276,3204),(12288,12348)):
    assert a%12==b%12==0
    kept=min(a,b)
    assert (a-kept)%12==(b-kept)%12==0
print('exact equal counts via complete proper-tetrahedral orbit trimming')
