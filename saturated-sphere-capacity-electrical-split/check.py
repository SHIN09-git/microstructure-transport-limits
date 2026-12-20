from fractions import Fraction as F
from itertools import product
def pair(n,t):
    a,b=3+n,-6-n
    c,d=t/2,3+t/2
    det=a*d-b*c
    A=(d*n-b*t)/det
    B=(a*t-c*n)/det
    assert 3*A-6*B==n*(1-A+B)
    assert 3*B==t*(1-A/2-B/2)
    assert A==(3*n+6*t+F(3,2)*n*t)/(9+3*n+F(9,2)*t+n*t)
    return A,B
for n,t in product((F(0),F(3),F(1000)),repeat=2):
    A,B=pair(n,t)
    if t==0: assert A==n/(3+n) and not B
    if (n,t)!=(0,0): assert 0<A<F(3,2)
    print('normal',n,'tangential',t,'capacity / 4pi',A)
assert F(3,2)*F(2,3)==1
print('hard normal/free tangential 4pi; both hard 6pi')
