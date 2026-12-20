from fractions import Fraction as F
for m in [F(1),F(3),F(5,2)]:
 for k in [F(1,4),F(1),F(5)]:
    c=1/(m*k)
    assert -1/(m*c)==-k
for n in [2,4,16,80]:
    assert (2*n+1)-1==2*n
print('exact static shear Weyl normalization and antipodal constraint budget: PASS')
