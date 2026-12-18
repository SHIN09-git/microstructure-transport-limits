from fractions import Fraction as Q
for k in (8, 12, 20):
    r=Q(1,2**(2*k))
    R=Q(1,2**k)
    d=r*R
    for name,eta in (('saturated',r*r),('crossover',d),
                    ('intermediate',Q(1,2**(2*k+k//2))),('bounded',r),
                    ('fixed',Q(1,20))):
        ratio=(r+eta)/(d+eta)
        if eta<=d:
            assert 1/(2*R)<=ratio<=2/R
        if d<=eta<=r:
            assert r/(2*eta)<=ratio<=2*r/eta
        if eta>=r:
            assert 1<=ratio<=2
        print(k,name,ratio)
