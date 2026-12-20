from fractions import Fraction as F
from math import comb,factorial,prod
for p in [2,3,4,7]:
    u=F(3,2); v=F(6,5)
    def Z(s):return sum(s**i for i in range(p+1))
    pi=[u**i/Z(u) for i in range(p+1)]
    L=[comb(p,i)*(-u)**(p-i) for i in range(p+1)]
    assert sum(x*y for x,y in zip(pi,L))==0
    assert sum(L[i]*v**i/Z(v) for i in range(p+1))==(v-u)**p/Z(v)
    for j in range(p):
        assert sum(L[i]*prod(range(i-j+1,i+1))*u**(i-j) for i in range(j,p+1))==0
    k=F(1,2*3**(2*p))
    H=[[k*pi[i]*L[i]*L[j] for j in range(p+1)] for i in range(p+1)]
    for j in range(p+1):
        assert sum(H[i][j] for i in range(p+1))==0
        for i in range(p+1):
            assert H[i][j]*pi[j]==H[j][i]*pi[i]
            if i!=j:assert pi[i]+H[i][j]>=pi[i]/2
    z=F(2,3)
    J=sum(F((-1)**(p-j)*comb(p,j),1+j*z) for j in range(p+1))
    assert J==(-1)**p*factorial(p)*z**p/prod(1+j*z for j in range(1,p+1))
    print("first visible order",p,"states",p+1,"kernel",J)
print("reversible higher-order blindness checks passed")
