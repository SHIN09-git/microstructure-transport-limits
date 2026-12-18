from fractions import Fraction as Q
from math import prod
B=[(Q(3,100),Q(13,100)),(Q(29,100),Q(49,100)),(Q(29,100),Q(49,100))]
C=[(Q(4,100),Q(12,100)),(Q(30,100),Q(48,100)),(Q(30,100),Q(48,100))]
D=Q(18,100)
steps=[Q(12,100),Q(22,100),Q(22,100)]
vol=lambda b:prod(y-x for x,y in b)
assert vol(B)==Q(1,250) and vol(C)==Q(81,31250)
assert vol(C)/(vol(B)+Q(2,10000))>Q(3,5)
for j,((lo,hi),(a,b)) in enumerate(zip(B,C)):
 assert lo<a<b<hi and a+steps[j]>hi and b+steps[j]<1
 assert D<lo or D>hi
for N in (5,11,21):
 assert N*(N-1)-(N-1)==(N-1)**2
print('exact marker bounding box/core volumes',vol(B),vol(C),'and conditional valid core probability >3/5')
print('bracket overshoot/support inequalities and exclusive turn-count arithmetic passed')
