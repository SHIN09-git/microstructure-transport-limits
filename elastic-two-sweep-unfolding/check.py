from fractions import Fraction as Q
from math import sqrt,ceil
x,y=Q(3,5),Q(4,5)
g1,g2=Q(25,37),Q(3,4)
f=lambda a,g:a-g*a**3
assert x*x+x*y+y*y==1/g1
assert f(x,g1)==f(y,g1)==Q(84,185)
assert (f(x,g2),f(y,g2))==(Q(219,500),Q(52,125))
assert 3*x*(1-x*x)-4*y*(1-y*y)==0
gap=1/sqrt(g1)-1/sqrt(g2)
assert gap>0 and ceil(1/gap)==17
print("shared fold 84/185; second settings 219/500 and 52/125")
print("exact width cancellation; example finite unfolding in at most 17 steps")
