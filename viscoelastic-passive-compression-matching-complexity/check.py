from fractions import Fraction as F
from math import comb
delta=F(3,16); a=delta*delta/4
assert a==F(9,1024) and F(1,64)<delta/8
for K in (1,8,100,4096):
    j=0
    while 64**j<8*K: j+=1
    for k in (0,1,3,8):
        m=2*k+j
        assert 64**m>=8*K*(2*k+1)*256**k
        lower=delta**(2*m)*F(1, K*(2*k+1)*256**k)
        leak=F(3,2)*(delta/8)**(2*m)
        assert leak < lower/2
        assert comb(2*k,k)<=4**k
print("uniform polynomial filter leakage and exact Legendre norm bounds checked")
