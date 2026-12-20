from fractions import Fraction as F
for p,g in ((3,F(0)),(3,F(1,2)),(3,F(3,4)),(4,F(0)),(4,F(1,2))):
    L=min(F(1,2),(1-g)/(p-2))
    assert 2*L<=1 and g+(p-2)*L<=1
    print('power',p,'beta exponent',g,'log length coefficient',L,'resistance coefficient / pi',1/(4*L))
