from fractions import Fraction as F
p=[(F(1),F(2)),(F(4),F(3)),(F(2),F(5))]
for c in [F(1,100),F(-1,100)]:
 for l,m in p:
    A=(l+2*m)/(8*m*(l+m))
    G=1/(8*A); mm=1/(1/m+2*c)
    ll=mm*mm/(mm-G)-2*mm
    assert 3*ll+2*mm>0
    assert (ll+2*mm)/(8*mm*(ll+mm))==A
    assert 1/(2*mm)-1/(2*m)==c
    for k in [F(1,4),F(3)]:
        N,T=F(3),F(-2)
        ch=N/k**2; d=T/k
        assert -c*k*k*ch*d==-c*N*T/k
print('exact CLM constant translation, invariant bulk coefficient and boundary cross signature: PASS')
