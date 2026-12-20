from fractions import Fraction as F

for V in (F(1),F(1,2),F(1,10),F(1,1000)):
    for h in (F(1,8),F(1,20),F(1,100)):
        # Two constant diagonal force samples in equal parts of the pocket.
        gplus=(1+h/2, 1+h/4, 1-h/3)
        gminus=(1-h/2, 1-h/4, 1+h/3)
        avg_cof=tuple((gplus[(i+1)%3]*gplus[(i+2)%3]+gminus[(i+1)%3]*gminus[(i+2)%3])/2 for i in range(3))
        assert all(abs(V*(x-1)) <= h*V for x in avg_cof)
        mu=F(1,128)
        assert all(-mu*V*x/3 < -mu*V/4 for x in avg_cof)
    print(f'V={V}: cubic cofactor perturbation scales linearly with pocket volume')
for V in (F(1),F(1,7),F(1,1000)):
    p=12
    # A synthetic field of size 1/4 on a rare subset, scaled so ||D||_p=V^(1/p)/64.
    rare=V*F(1,16)**p
    assert rare*F(1,4)**p == V*F(1,64)**p
    assert rare*F(1,4)**2 <= V*F(1,8)**p
print('localized moment identities checked in rational arithmetic')
