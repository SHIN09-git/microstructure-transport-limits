from fractions import Fraction as F
from itertools import product, permutations
# adaptive two-query example: first group 0, then query group chosen by first answer.
p=F(1,4)
for obs in product((0,1),repeat=2):
 idx=(0,obs[0])
 fac=[]
 for i in range(2):
  fac.append([F(1,2),F(1,2)])
 for j,y in zip(idx,obs):
    for b in (0,1):fac[j][b]*=1-p if y==b else p
 raw={(a,b):fac[0][a]*fac[1][b] for a,b in product((0,1),repeat=2)}
 S=sum(raw.values())
 for a,b in raw:
    assert raw[a,b]/S==(fac[0][a]/sum(fac[0]))*(fac[1][b]/sum(fac[1]))
n=5
score=lambda v:sum(v)+sum(v[i]*v[i+1] for i in range(n-1))
for order in permutations(range(n)):
 v=[0]*n;scores=[score(v)]
 for i in order:
    v[i]=1;scores.append(score(v))
 assert all(b-a>=1 for a,b in zip(scores[:-1],scores[1:]))
 assert all(sum(a<=x<=a+2 for x in scores)<=3 for a in range(8))
print('four adaptive transcripts preserve exact product posterior')
print('120 monotone chains: width-2 intervals contain at most three vertices')
print('PASS')
