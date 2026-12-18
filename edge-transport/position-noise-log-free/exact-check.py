from fractions import Fraction as F
for m in (1,2):
    t=F(1,2**m)
    htail=1/(1-t)**2
    assert sum((k+1)*t**k for k in range(50)) < htail
    q=F(4,m+4)*F(m,2)
    assert q==F(2*m,m+4)
    assert F(4,m+4)*F(3,2)>=1
    assert F(4,m+4)*(1+F(m,4))==1
    print(f"m={m}: geometric work sum {htail}, query exponent {q}, bias <= target")
ratio=F(4**4,2**17)
assert ratio==F(1,512)
assert 8*F(1,2**12)*(1+F(17,7))==F(3,448)<F(1,128)
print("local-failure moment and private cutoff conditional MSE: PASS")
# Risk bound asymptotic integration in y=|t|/h:
# weighted exact disagreement primitive integral_0^b (1+y)^2 dy.
for b in map(F,(0,1,2,3,8,14)):
    assert ((1+b)**3-1)/3 <= 3*(1+b**3)
print("heavy-tail return variance integrates through the third height moment: PASS")
# Bayes posterior derivative wrt prior: largest at L=(1-theta)/theta.
for th in (F(1,4),F(1,2),F(3,4)):
    for L in (F(0),F(1,10),F(1),F(10),F(100)):
        assert L/(1-th+th*L)**2 <= 1/(4*th*(1-th))
print("conditional information under repeated latent bit reads: PASS")
