from fractions import Fraction as Q
for k in (4,8,12):
    p=Q(1,2)-Q(1,2**k)
    g=1-2*p
    t=(1-p)/p
    assert t-1 <= 4*g
    print('g',g,'KL upper via log t <= t-1',4*g*g)
for m in (64,256,1024):
    r=Q(1,m*m)
    assert m*m*r==1
    print('ideal registration budget',m,'feature scale',r)
