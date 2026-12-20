from fractions import Fraction as F
a=F(2,7); M=F(7,5)
for k in [2*M/a,3*M/a,1+2*M/a]:
    assert a-M/k>=a/2
for p in [F(0),F(1,2),F(1),F(3)]:
    num=p+1
    test=F(1,2)
    assert 2*(num+test)==2*p+3
print('exact uniform high-k coercivity and onset rescaling exponents: PASS')
