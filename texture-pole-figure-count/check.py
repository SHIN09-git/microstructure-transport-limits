from fractions import Fraction as F
assert 3-2*F(3,5)*3+F(3,5)**2*5==F(6,5)
for j in [1,2,3]:
    assert (5*j- (3 if j%2 else 4))%8
a,b=2,1
for _ in range(25):
    x=a*a-a*b-b*b;y=a*a+a*b-b*b
    assert abs(x)==1 and x*y==a**4-3*a*a*b*b+b**4
    assert F(a**4+b**4,(a*a+b*b)**2)-F(3,5)==F(2*x*y,5*(a*a+b*b)**2)
    a,b=a+b,a
print('exact cubic projection normalization, no-blind Miller residues and near-blind Fibonacci family: PASS')
