from fractions import Fraction as F
from math import comb,prod
k=3; h=F(1,32)
t=[1+i*h for i in range(2*k)]
w=[F((-1)**i*comb(2*k-1,i),2**(2*k-2)) for i in range(len(t))]
assert all(sum(z*x**j for z,x in zip(w,t))==0 for j in range(2*k-1))
assert sum(z for z in w if z>0)==1
assert sum(z for z in w if z<0)==-1
assert abs(sum(z*x**(2*k-1) for z,x in zip(w,t)))>0
print('alternating two three-atom laws: five matched moments, grid separation 1/32')
ss=list(map(F,(1,4,9,16,25)))
weights=[prod(x+s for s in ss)/(x*prod(x-y for y in t if y!=x)) for x in t]
assert sum(z>0 for z in weights)==sum(z<0 for z in weights)==k
assert all(sum(z*x/(x+s) for z,x in zip(weights,t))==0 for s in ss)
assert sum(weights)!=0
print('five fixed harmonics cannot identify six unknown-weight/site parameters including curvature')
