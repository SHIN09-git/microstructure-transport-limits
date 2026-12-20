from fractions import Fraction as F
C=F(1); x=F(2); y=F(1,4); rates=(F(1),F(2)); masses=(F(1,2),F(1,8))
M=sum(m/((r-x)**2+y*y) for m,r in zip(masses,rates))
assert M==F(42,17)>C
assert all(y*(C-g*M)<0 for g in (1,2,10))
assert all((r+1j)!=(r+2j) for r in rates)
print("two-memory example: Poisson slope 42/17 > C throughout modes lambda >= 1")
