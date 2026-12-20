from fractions import Fraction as Q
A,B=Q(3),Q(5)
l1,l2=Q(2),Q(-3)
v1,v2=l1/A,l2/B
D=l1*v1+l2*v2-(A*v1*v1+B*v2*v2)/2
assert 2*D==l1*l1/A+l2*l2/B
for c in (Q(1,2),Q(7,6),Q(2)):
    vv1,vv2=c*l1/A,c*l2/B
    assert c*l1*vv1+c*l2*vv2-(A*vv1*vv1+B*vv2*vv2)/2==c*c*D
for eta in (Q(1,4),Q(1),Q(7,3)):
    exponent=eta/(eta+Q(1,2))
    assert exponent==1-Q(1,2)/(eta+Q(1,2))
print('exact quadratic relaxation, squared response scaling and release-rate balance: PASS')
