from math import exp
def opt(g,T,W):
    assert W*T>=1
    L,U=0.,T/2
    for _ in range(80):
       a=(L+U)/2
       if W*(T-(T-2*a)*exp(-g*a))<1:L=a
       else:U=a
    a=(L+U)/2; b=W*(1-exp(-g*a));C=2*b/g
    assert abs(2*W*a+b*(T-2*a)-1)<2e-14
    E=C-2*W*W/g*((1-exp(-2*g*a))/g-2*a*exp(-g*a))
    return E
for g in [.3,1,4,12]:
    ideal=2/(2+g)
    uni=2*(g-1+exp(-g))/g**2
    for W in [1,1.2,2,4]:
        E=opt(g,1,W)
        assert ideal<=E+1e-12 and E<=uni+1e-12
    print(f"gamma*T={g:g}: uniform {uni:.5f}, capped W*T=2 {opt(g,1,2):.5f}, uncapped {ideal:.5f}")
print('capped spectral-envelope waveform normalization and energy: PASS')
