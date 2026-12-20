from fractions import Fraction as F
# local modulus numerators with common denominator (s+1)(s+4)
N1=lambda s:4*s*s+11*s+4
N2=lambda s:8*s*s+21*s+4
for r,M,other in [(1,F(3,2),4),(4,F(8,3),1)]:
    s=-r
    res=2*N1(s)*N2(s)/F((other-r)*(N1(s)+N2(s)))
    assert res==-r*M
    assert N1(s)+N2(s)!=0
assert F(16,3)-1-F(3,2)-F(8,3)==F(1,6)
assert 3*0**2+8*0+2>0 and 3*(-1)**2+8*(-1)+2<0 and 3*(-4)**2+8*(-4)+2>0
print("two intrinsic residues match homogenized amplitudes; extrinsic mass 1/6")
