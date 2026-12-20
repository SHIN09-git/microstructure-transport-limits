from fractions import Fraction as Q
for e in (Q(1,3),Q(1,31),Q(3,71),Q(1,1001)):
 for H in (Q(3),Q(11),Q(30),Q(127),Q(10001)):
  N=min(1/e,H)
  target=1/e**2/N
  assert target==max(1/e,1/(e**2*H))
  assert target<=1+N+1/(e**2*N)<=1+2*target
  assert e*(2/(4*e)+(-2)*(-1/(4*e)))==1
  for lam in (Q(1,5),Q(1),Q(141),Q(50001)):
   assert min(1+lam,1+target)==1+min(lam,target)
print("Exact matching rounded-core balance and barrier optimization: PASS")
