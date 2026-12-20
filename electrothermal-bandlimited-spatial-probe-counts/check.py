from collections import Counter,defaultdict
from itertools import product
for d,K,expected in [(2,2,(6,8)),(2,8,(42,16)),(3,2,None)]:
 B=list(product(range(-K,K+1),repeat=d))
 shells=defaultdict(list)
 for k in B:shells[sum(x*x for x in k)].append(k)
 D=max(map(len,shells.values()))
 M=len(B)
 if expected: assert (len(shells),D)==expected
 m=2*K+2;v=[m**j for j in range(d)];P=2*K*sum(v)+1
 kdot=lambda k:sum(x*y for x,y in zip(k,v))
 assert len(set(kdot(k)%P for k in B))==M
 for U in shells.values():assert len(set(kdot(k)%P for k in U))==len(U)
 print(d,'dimensions, cutoff',K,'modes',M,'shells',len(shells),'exact optimal ports',D)
print('PASS')
