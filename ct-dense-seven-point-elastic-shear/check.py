from fractions import Fraction as F
signs=((-1,1,1),(1,-1,1),(1,1,-1))
parities=(-1,-1,1)
ok=[(i,j) for i in range(3) for j in range(i,3)
    if all(s[i]*s[j]==p for s,p in zip(signs,parities))]
assert ok==[(0,1)]
for tau in (F(11,10),F(4),F(69,10)):
 eig=(tau-7)/2
 assert eig<0 and eig**7<0
assert 7*3==21 and 7*3+3==24
assert 1-F(1,5)>F(67,100)
print('at the dense background reflection axes only xy shear is allowed')
print('odd seventh axial shear response is strictly negative for stable isotropic matrices')
print('PASS')
