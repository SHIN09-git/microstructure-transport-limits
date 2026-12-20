from fractions import Fraction as Q
phi=Q(1,1000)
w=phi/1000
assert 6*w < phi/100
missing= w*w/32
contrast=w/8
low=(missing+contrast*2*w)/(4*w*w)
assert low==Q(9,128)<Q(1,4)
shadows=Q(1,32)+Q(1,8)+Q(1,32)
high=1-shadows
assert high==Q(13,16)>Q(3,4)
assert low < Q(1,2) < high
for j in range(2,16):
    h=Q(1,2**j)
    t=Q(1,3)
    weak=(h**4+t*h**4)
    assert weak/h**4==1+t
print('normalized shell spans ≤0.006 of hard volume; conservative complementary bracket 9/128 < 1/2 < 13/16')
print('strict finite-contrast example eta=h^4/3 leaves weak energy at order h^4')
print('PASS normalized arithmetic; analytic Vitali packing and Poincare-Miranda are separate')
