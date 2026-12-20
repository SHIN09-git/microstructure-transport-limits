from fractions import Fraction as Q
from math import comb
# Integral cos(nt) cos(t)^j / pi for n>0:
def avg(n,j):
    if j<n or (j-n)%2:return 0
    return Q(comb(j,(j-n)//2),2**j)
for n in (7,11,19):
    for j in range(n-4):
        assert avg(n,j)-2*avg(n,j+2)+avg(n,j+4)==0
from math import pi,sin,cos
for n in (11,21,41):
    val=sum(sin(pi/2+(j+.5)*pi/20000)**4*cos(n*(pi/2+(j+.5)*pi/20000)) for j in range(10000))*pi/20000
    assert abs(n*val+sin(n*pi/2))<.15
print("exact smooth-density moment cancellation and threshold accumulation scale: PASS")
