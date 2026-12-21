from fractions import Fraction as F
from math import comb
cnt=0
for Q in (2,3,8,31,64,256,1024):
 for a in (F(1),F(3,2),F(2),F(5),F(Q,2),F(Q),F(4*Q)):
  m=max(3,Q//a+1)
  assert a*m>Q and m <= 4*max(1,Q/a)
  cnt+=1
S={-7,1,14}; N=5
guard={j+n for j in S for n in range(-N,N+1)}
out=set(range(-25,26))-guard
c={n:F(comb(2*N,N+n),4**N) for n in range(-N,N+1)}
assert all(c.get(j-q,0)==0 for j in S for q in out)
print('uniform cone exclusion/scale checks',cnt)
print('exact scattered guard size',len(guard))
print('PASS')
