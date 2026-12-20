from fractions import Fraction as Q
from math import floor
checks=0
for A in map(Q,[-9,-3,-1,0,1,2,8]):
 for B in (Q(-3),Q(-1,5),Q(0),Q(1,9),Q(3)):
  if not(A or B):continue
  d=abs(A)+abs(B)
  if A*B<0:
   star=-A/B
   near=floor(star+Q(1,2))
   good=lambda k:(k-near)%2!=0
  else:good=lambda k:True
  for k in range(1,100):
   if good(k):
    assert abs(A+B*k)>=d/(2*k+3)
    checks+=1
print("Exact log-parity conditioning inequalities:",checks)
for r,g in ((Q(3,2),Q(4,9)),(Q(4,3),Q(3,4)),(Q(2),Q(1))):
 for j in range(1,10):
  a=Q(7,5)
  assert g*(4*r*a)**j-g*(r*a)**j-(4*a)**j+a**j==(g*r**j-1)*(4**j-1)*a**j
print("Exact dilation moment factors: PASS")
for lo,hi in ((Q(1),Q(3,2)),(Q(3,4),Q(9,4))):
 w=(lo+hi)/(hi-lo)
 T=[Q(1),w]
 for j in range(2,16):T.append(2*w*T[-1]-T[-2])
 assert all(T[j]>T[j-1]>0 for j in range(1,len(T)))
print("Chebyshev exterior normalization: PASS")
