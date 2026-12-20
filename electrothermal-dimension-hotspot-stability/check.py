from fractions import Fraction as F
h=F(2); l=[F(3),F(6),F(11),F(18)]; power=[F(1,3),F(2,3),F(4,5),F(1,7)]
E=sum(q/a for q,a in zip(power,l))
for t in map(F,(0,1,6,50)):
 R=sum(q*a/(a*a+t*t) for q,a in zip(power,l))
 assert R<=E<=(1+t*t/(l[0]*l[0]))*R
amps=[F(1,3),F(3,7),F(2,9),F(1,11)]
E2=sum(a*v*v for a,v in zip(l,amps))
assert sum(amps)**2<=E2*sum(1/a for a in l)
print('exact one-read energy enclosure and Fourier trace control')
print('PASS')
