from fractions import Fraction as Q
from itertools import product
S,alpha,d=Q(1,10),Q(1,1000),Q(1,5)
factor=33/(2*(1+d)**2)
assert factor==Q(275,24)>Q(1145,100)
tv=64*Q(22,7)*S*S*alpha*alpha*((1+d)**2-1)
assert tv<Q(9,10000000)
for N in (3,5,11,23):
 for m in ('row','column'):
  seq=[(i,j) for j in range(N) for i in (range(N) if j%2==0 else range(N-1,-1,-1))]
  if m=='column': seq=[(j,i) for i,j in seq]
  assert seq[0]==(0,0) and seq[-1]==(N-1,N-1)
  parity=[sum(abs(a[j]-b[j])==1 for a,b in zip(seq,seq[1:]))%2 for j in range(2)]
  assert parity==[0,0]
print('exact nominal holonomy parity (both orientations) passed')
print('8 protected high disks, one protected low disk; areas in units pi:',8,'times radius squared and',Q(3,500)**2)
print('uniform limit ratio lower bound:',factor)
print('uniform D8 limsup upper bound using pi < 22/7:',tv)
