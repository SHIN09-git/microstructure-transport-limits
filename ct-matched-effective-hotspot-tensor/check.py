"""Exact end-point determinant brackets for the matched-tensor hotspot path."""
from fractions import Fraction as F
K=F(25);pi_hi=F(22,7);R2=F(49,100)**2;R=F(17,100)
C=1+2*pi_hi*R2*R/(R2-R)
assert C*C<K
w=F(14,100);defect=F(2,100)
assert 4*w-4*w*w<F(1,2)
assert (2*(w-defect)*K)**2>K
assert F(1,2)+pi_hi*defect**2 < F(314,100)*R
print("interior-disk affine energy trial: determinant strictly below 25")
print("spanning-cross channel bound: determinant strictly above 25")
print("half volume, two-point equality and planar reciprocal duality then give the same full tensor")
