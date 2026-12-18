from fractions import Fraction as Q
from itertools import product
d=Q(1,80)
for u,v,p in product((Q(0),Q(1,10),Q(2,5)),(Q(0),Q(1,5)),(Q(0),Q(1,4),Q(1))):
 g=1-u-v; mu=u+g*p
 for a,b,c in product((-1,1),repeat=3):
  uh=u+a*d; wh=1-v+b*d; mh=mu+c*d
  assert wh-uh>=g/2
  assert abs((mh-uh)/(wh-uh)-p)<=4*d/g
assert (Q(16,3)**2)/Q(3,16)<160
print('exact adverse-sign calibration error checks passed')
print('logistic-posterior to chi-squared KL multiplier is <160')
