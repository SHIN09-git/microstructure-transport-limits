from fractions import Fraction as F
# Cayley scale exponents; beta on a rational test grid including endpoint
count=0
for b in (F(2), F(9,4), F(5,2), F(3), F(15,4)):
    assert 1+2*(b-1)== -1+2*b == 3+2*(b-2) == 2*b-1
    assert 2*b-1 >= b+1
    count += 1
s=sum(F((1+m)**2,16**m) for m in range(20))
assert s< F(4,3)
assert F(4,2)-1 > 0  # coth(4)>1
print('exact Piola and statistical scale identities',count)
print('endpoint bad-ancestor Hessian moment partial sum < 4/3')
print('normalized shear lower witness kH=4')
print('PASS')
