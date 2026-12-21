from itertools import product
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
def local(i,j,k,c):
 X=(-1)**i;Y=(-1)**j;Z=(-1)**k;D=(-1)**(i+j+k+c)
 pp=(i%3,j%3,k%3,i%5);ss=(X,Y,Z,D)
 word=tuple(b for a,p in zip(ss,pp) for b in (p==0,(p==0 and a==1) or (p==1 and a==-1)))
 return (X,Y,Z,*pp),word
g=list(product(range(30),range(6),range(6)))
counts=Counter(local(*u,0)[0] for u in g)
assert len(counts)==len(g)==1080 and set(counts.values())=={1}
for p in (3,5):
 for shift in range(p):
    assert sum(int((i+shift)%p==0)-int((i+shift)%p==1) for i in range(p))==0
C=[[local(*u,c)[1] for u in g] for c in (0,1)]
assert [sum(map(sum,v)) for v in C]==[2592,2592]
assert [sum(all(t) for t in v) for v in C]==[1,0]
@lru_cache(None)
def path(j,used):
 if used==255:return F(1)
 return sum(path(i,used|(1<<i))/abs(i-j)**3 for i in range(8) if not (used>>i)&1)
r=sum(path(i,1<<i) for i in range(8))
assert r>2  # both monotone paths have weight 1, and all other weights are positive
print('1080 CRT states; private mean-zero shifts; both added-center counts 2592')
print('all-eight occupied clusters: 1 versus 0')
print('exact positive eighth-word path coefficient exceeds 2')
print('PASS')
