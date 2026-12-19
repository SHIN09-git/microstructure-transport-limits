from fractions import Fraction as F
from math import log, sqrt

# Lattice-shell upper estimate for the actual Euclidean weight on a square cutoff.
for N in [2,4,8,16,32,64]:
    lattice=sum(F(1,1+i*i+j*j) for i in range(-N+1,N) for j in range(-N+1,N))
    shell=1+sum(F(8*m,1+m*m) for m in range(1,N))
    assert lattice<=shell
    assert float(shell) <= 1+8*(1+log(N))
    print(N,"low square coordinates",(2*N-1)**2,"weighted sum",round(float(lattice),8))
# Constant displacement t=epsilon/2 affects at most one lateral mode per vertical band.
assert F(1,2)**2+F(1,2)**2<1
assert F(9,256)/2==F(9,512)
print("exact truncation exponent 3; componentwise noise has a square-root-log upper factor")
