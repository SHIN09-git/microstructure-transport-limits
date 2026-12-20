from fractions import Fraction as F
for p in (F(5,4),F(3,2),F(7,4)):
    h=1/(4-p)
    q=F(4)/(4-p)
    assert 2*h==1-(2-p)*h
    assert 2-2*(2-p)/(4-p)==p+(2-p)**2/(4-p)==q
    print('p',p,'corner radius exponent',h,'energy exponent',2*h,'flux exponent',q)
print('checker jump minimizer: four jumps of magnitude 1/2')
