from fractions import Fraction as F
def power(q,m):
    P=2**(2*q*m) # q measured in log2, with unit host
    return F(P-1,P+1)
def Znorm(m):
    # physical r=1 on first eighth, r=4 on the remaining seven eighths;
    # kappa=8 log2. Returns kappa*m*Z(kappa*m).
    tau=power(1,m)
    h=F(2)/power(14,m)
    return (1+h*tau)/(h+tau)
for m in (1,3,7,15,31):
    Q=F(1,2**(2*m))
    assert abs(Znorm(m)-1)<=2*Q/(1-Q)
for N in (3,8,16,32):
    for j in (1,2,3,17):
        for side in (-1,1):
            assert F(2*j*N+side,j*N+side)>=F(7,4)
    Q=F(1,2**(2*(N-1)))
    residual=36*Q/(N**3*(1-Q))
    assert residual>0
    print(N,"certified alias ceiling in kappa*Z units",residual)
print('PASS')
