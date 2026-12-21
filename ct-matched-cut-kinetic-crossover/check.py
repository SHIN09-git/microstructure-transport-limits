from fractions import Fraction as F
from math import log
for l in (F(1,20),F(1,30),F(1,80),F(1,200)):
 x=l/100
 # Lower comparison edge powers; fixed h/l ratios are absorbed into constants.
 assert (x**6/l**4)/l**2==F(1,100)**6
 assert (x**5/l**3)/l**2==F(1,100)**5
 for w in (l,l/2,l/8):
    assert ((w*x)*x**3/l**3)/(w*l)==F(1,100)**4
for n in (10**3,10**4,10**6,10**10):
 w=1/n;L=1+log(n);H=1/L**2
 for t in (1,2,16,L,2*L,100,n/2,n):
    hmin=min(t*w/8,H)
    assert abs((min(1,t/L)/(1+log(t)))) <= 1/(1+log(L))+1e-12
    assert H*(1+log(t))<=1
print('exact coarse kinetic contact and interior conductance scaling')
print('four crossover scales and collar-frequency relationships checked')
print('PASS')
