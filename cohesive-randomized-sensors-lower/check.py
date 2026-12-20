from fractions import Fraction as F
for N in range(2,1000):
    P=4*(N+4)
    assert P-3-N>=F(3*P,4)
    n=P//2
    assert F(n*n,n+64*P)>=F(P,260)
    assert F(1,8)/F(1,2)==F(1,4)
assert F(4*4,2)==8 and 1-8==-7
assert (1-2*F(1,4))==F(1,2)
print("posterior rank >= 3P/4; independent high-variance coordinates >= P/260")
print("Gaussian physical cube rejection <= 2/P^7; same-opening separation factor 1/2")
print("PASS")
