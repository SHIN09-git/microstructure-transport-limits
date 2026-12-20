from fractions import Fraction as F
# H(a,b)=2ab/(a+b); relaxed C=(1,2), amplitudes=(1,3).
def grads(a,b): return 2*b*b/(a+b)**2, 2*a*a/(a+b)**2
A0,A1=grads(F(1),F(2)); B0,B1=grads(F(2),F(5))
A=(A0,3*A1); B=(B0,3*B1)
I=lambda r:sum(a/x for a,x in zip(A,r))*sum(b*x for b,x in zip(B,r))
assert I((F(1),F(1)))==I((F(7),F(7)))
assert I((F(1),F(1)))!=I((F(2),F(1)))
assert all(x>0 for x in A+B)
print("exact common-shift invariant and nontrivial mismatch for harmonic two-phase modulus")
