from itertools import product
from fractions import Fraction as F
for d,K in [(2,2),(2,4),(3,2)]:
 B=4*K*K+3
 pairs=[(i,j) for i in range(d) for j in range(i,d)]
 weights=[B**i for i in range(len(pairs))]
 W=sum(weights);delta=F(1,4*K*K)
 v=[(2*K+2)**i for i in range(d)]
 P=2*K*sum(v)+1; D={}
 for k in product(range(-K,K+1),repeat=d):
  t=sum(x*x for x in k)+delta*sum(w*k[i]*k[j] for w,(i,j) in zip(weights,pairs))/W
  D.setdefault(t,[]).append(k)
  if any(k):assert (2*sum(x*y for x,y in zip(k,v)))%P
 for q in D.values():
  assert len(q)==1 and not any(q[0]) or len(q)==2 and q[0]==tuple(-x for x in q[1])
 ordered=sorted(D)
 assert min(b-a for a,b in zip(ordered,ordered[1:]))>=delta/W
 print(d,'dimensions cutoff',K,'exact paired spectrum;',len(D),'distinct shells')
print('PASS')
