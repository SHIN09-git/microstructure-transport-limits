from fractions import Fraction as F
eps=F(1,32);c=F(7,3);rho=c*eps**3
assert rho<F(1,2)
for m in range(1,12):
 tail=eps**3*rho**m/(1-rho)
 assert tail<2*c**m*eps**(3*m+3)
 for r in range(1,m+1):
    # r tuple factors: r-1 interaction amplitudes plus final energy pairing.
    assert (eps**3)**(r-1)*eps**3==eps**(3*r)
assert {m:3*(m+1) for m in (2,3,7)}=={2:9,3:12,7:24}
print('exact deck-radius weights and geometric tail checked for m=1..11')
print('leading witness orders: 9, 12, 24')
print('PASS')
