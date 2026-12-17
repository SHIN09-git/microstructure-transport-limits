#!/usr/bin/env python3
from fractions import Fraction as F

r,a,l,t1,t2=map(F,['.0002','.00014','.3357','.0588','.07535'])
δ=F('.000025')
b=1-a-l-2*t1-2*t2
c=(F(1,2)-a*r-l*(1-r)-t1*r-t2*(1-r))/(b+t1+t2)
s1=(c-r)/t1;s2=(1-r-c)/t2
assert min(a/2,l/2,b/4)>δ
V=4*(s1+s2)
dvol=δ*δ*V/2; d2=2*dvol
assert d2<F('.000000035')
assert max(s1,s2)*δ/4 < F('.000075')
print('width total variation',V,'max two-smoothing volume difference',dvol,
      'true all-offset D2 upper',d2,f'{float(d2):.12g}')
print('plateau endpoint neighborhoods',a/2,l/2,b/4,'match four locally rounded ramp integrals')
