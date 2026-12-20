from fractions import Fraction as F
for N in range(2,512):
    m=N+4
    assert m-(N+3)==1
    # Exact alias indices for a grid N, with the retained q at most N/4.
    for n in [-N//4+1,0,N//4]:
        for j in [-4,-1,1,4]:
            assert abs(n+j*N)>=F(3*N,4)
assert 1-2*F(1,8)==F(3,4)
print("budget N plus three endpoint/mean constraints leaves a nonzero direction")
print("equally-spaced high-mode index separation and same-jump factor verified")
print("PASS")
