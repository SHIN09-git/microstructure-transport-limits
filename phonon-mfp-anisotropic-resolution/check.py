from fractions import Fraction as Q
from itertools import product
from math import factorial
def multi(n,k):
    if k==1:
        yield (n,)
    else:
        for a in range(n+1):
            for b in multi(n-a,k-1): yield (a,)+b
def val(x,b):
    z=Q(1)
    for y,e in zip(x,b):z*=y**e
    return z
w=(Q(1,9),Q(-1,7),Q(1,13)); x=(Q(1,5),Q(1,3),Q(-1,11))
for n in range(2,16,2):
    z=0
    for a in multi(n,3):
        k=factorial(n)
        for b in a:k//=factorial(b)
        z+=k*val(x,a)*val(w,a)
    assert z==sum(a*b for a,b in zip(w,x))**n
print('exact mixed-moment extraction sanity check: PASS')
