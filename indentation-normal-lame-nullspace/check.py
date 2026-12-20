from fractions import Fraction as F
for lam,mu in [(F(1),F(1)),(F(0),F(3)),(F(-1,2),F(1))]:
    b=mu/(lam+mu)
    assert lam*2*b+2*mu*b==2*mu
    assert lam*2*b+2*mu*(b-1)==0
    for t in [F(0),F(1,3),F(1),F(3)]:
        N=(b-t,b+t,-t); X=(1+b-t,b-1+t,1-t)
        assert N[0]+N[1]==X[0]+X[1]==2*b
        assert N[0]**2+N[1]**2+2*N[2]**2==2*b*b+4*t*t
        assert N[0]*X[0]+N[1]*X[1]+2*N[2]*X[2]==2*b*b+4*(t*t-t)
print('exact normal and virtual tangential Fourier strain contractions: PASS')
