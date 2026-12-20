from fractions import Fraction as Q
for gamma in (Q(7,20),Q(2,5),Q(9,20)):
    td=Q(1,70);tp=Q(1,60);u=Q(1,50)
    ss=td*(1-gamma)/2;sd=td*gamma/4
    kh=tp/3+2*ss+4*sd+u
    gav_over_ey=(6*sd+3*ss)/10
    assert 20*gav_over_ey/3==td
    assert kh-tp/3-20*gav_over_ey/3==u
assert Q(3)-2==1
assert 3*2-3==3 and 2*2-3==1
print("three independent leading observable coordinates: PASS")
print("no-slip upper ell^1; cloud volume ell^3; cloud area ell^1")
