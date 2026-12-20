from fractions import Fraction as F
from math import prod
for n in (3,5,8,12):
    modes=[2*n+2*j+1 for j in range(n+1)]
    x=[F(1,a*a) for a in modes]
    w=[1/prod(a-b for k,b in enumerate(x) if k!=j) for j,a in enumerate(x)]
    W=sum(abs(z) for z in w); w=[z/W for z in w]
    assert all(sum(z*a**k for z,a in zip(w,x))==0 for k in range(n))
    val=abs(sum(z/(1+a) for z,a in zip(w,x)))
    bound=max(x)**n/(1-max(x))
    assert 0<val<bound
    print('cancelled moments',n,'exact-transform magnitude',f'{float(val):.6g}','geometric bound',f'{float(bound):.6g}')
