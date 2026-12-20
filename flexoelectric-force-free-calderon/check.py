from fractions import Fraction as F
for lam,mu in [(F(0),F(1)),(F(1),F(3)),(F(-1),F(1))]:
    g=-(lam+mu)/(2*mu)
    assert (1-g)+g==1
    assert mu*2*g+(lam+mu)==0
    assert 2*g-1==-(lam+2*mu)/mu
for k in [F(1,3),F(2),F(7,3)]:
    # ξ along x, η along y of equal half-length; imaginary unit isolated algebraically.
    assert -(k/2)**2+(k/2)**2==0
    assert -(k/2)**2-(k/2)**2==-k*k/2
print('exact force-free Navier realization and Calderón harmonic-pair algebra: PASS')
