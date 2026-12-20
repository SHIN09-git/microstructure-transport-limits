from itertools import product
from fractions import Fraction as F
def majority(y):return int(2*sum(y)>len(y))
for bit in (0,1):
  for kind in (0,1,2):
    masses=[F(0)]*3;expect=F(0);total=F(0)
    for errors in product((0,1),repeat=7):
      prob=F(1)
      for j,e in enumerate(errors):
        # A fresh but history-dependent oracle, not constant symmetric noise.
        rate=F(1+(2*j+sum(errors[:j])+kind+bit)%3,12)
        assert rate<=F(1,4)
        prob *= rate if e else 1-rate
      y=[bit^e for e in errors]
      M=[majority(y[:n]) for n in (1,3,7)]
      total+=prob
      for j in range(3):masses[j]+=prob*M[j]
      S=[M[0],M[0]+4*(M[1]-M[0]),M[0]+4*(M[1]-M[0])+16*(M[2]-M[1])]
      expect+=prob*(F(3,4)*S[0]+F(3,16)*S[1]+F(1,16)*S[2])
    assert total==1 and expect==masses[-1]
print('exact adaptive-noise prefix telescopes to last truncated majority',6)
for L in range(1,20):
  assert sum(F(2**j,4**j) for j in range(L))<2
print('dyadic random-work factor bounded by 2')
print('PASS')
