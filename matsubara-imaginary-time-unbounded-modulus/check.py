from fractions import Fraction as Q
beta=c=A=Q(1)
assert A>beta/2 and A*c<Q(3,2)  # pi>3
co=1-(c*beta/2)**2/2
assert co==Q(7,8)
for y in (4,8,12,16):
    exponent=(co*Q(2**y,2)).__floor__()
    assert exponent==7*2**(y-4)
    print(y,"tentative curve <= 2^(-%d)"%exponent)
print("PASS")
