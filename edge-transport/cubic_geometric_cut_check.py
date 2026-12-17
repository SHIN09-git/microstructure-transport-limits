from fractions import Fraction as F
from math import factorial
g=F(9,2000);s=(1-g)/2;b=F(1,10);r=F(1,8000000);B=F(103,1000)
eta=F(1,10**6);v=F(7,4);w=F(5,4)
q=8*b*r-4*r*r
delta=(b-r)*g*g-g**3/12
assert r+g/4 < b and delta>0 and 0<q<4*b*b
dB3=((2*s)**3+3*g*q-F(1,2))/8
dA3=dB3+3*delta/8
assert 0<dB3<dA3<(s-B)**3
assert 2*((b-r)/v+(B-b)/w) < 2*s
cutlo=1-4*s*s-4*b*g
assert 0<cutlo<1
d8=48*delta
assert d8 < F(1,10**4)
print("exact geometric cuts high",q,"and low",cutlo)
print("both clipped chambers fit all flares and leave all central coordinate slices unchanged")
print("D8 upper bound",d8,"decimal",format(float(d8),'.13g'))
a1,a2=F(9106,1000),F(13593,1000)
assert sum(a1**i/factorial(i) for i in range(65))>1+g/(4*r)
assert sum(a2**i/factorial(i) for i in range(65))>b/r
R=4*a1/(3*b)+(1/v+v/3)*a2/(2*b)+(1/w+2*w/3)*(1/b-1/B)/2+1/(4*B**2)
KB=(q+(1-q)*eta)/g
ratio=1/(R*KB)
assert ratio>F(1828,100)
print("certified resistance upper",R,"weak upper",KB)
print("exact lower ratio",ratio,"decimal",format(float(ratio),'.12f'))

z0=F(1,40)
assert r+g/4<z0<b
assert 2*(b-r)/v<2*s
az=F(12207,1000)
assert sum(az**i/factorial(i) for i in range(65))>z0/r
G=4*a1/(3*b)
C=(1/v+v/3)/(2*b)
R1=G+C*az+1/(4*b*z0)
R2=2*b/(b-z0)*(G+C*a2+1/(4*b*b))
sharp=(1/R1+2/R2)/KB
assert sharp>F(2765,100)
print("disjoint rectangular current reciprocal energies <",R1,"and",R2)
print("stronger all-direction certified ratio",sharp,"decimal",format(float(sharp),'.12f'))
