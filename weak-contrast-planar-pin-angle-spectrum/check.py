from fractions import Fraction as Q
n=0
for r in map(Q,range(1,8)):
 for m in map(Q,range(2,12)):
  for d in (Q(1,8),Q(1,4),Q(3,7)):
   a=r-d; ac=2*r-a
   assert (1/(2*r)-1/(m+ac))/(m*m-a*a)==1/(2*r*(m+a)*(m+ac))
   n+=1
print("Half-line Green cancellation:",n)
for r in (Q(1,7),Q(1),Q(7,3)):
 for k in map(Q,range(1,30)):
  eta=(r/k)**2
  assert 1/(2*(1+4*eta))==k*k/(2*(k*k+4*r*r))
  C=1+2*eta
  for u in (Q(1,3),Q(1,33),Q(1,333)):
   lhs=(1/(2*(C+2*r*u/k))-1/(2*C))/u
   assert lhs==-(r/k)/(C*(C+2*r*u/k))
print("Endpoint and square-root coefficient: PASS")
