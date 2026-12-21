from itertools import product,combinations

def alternation(seq):
 return sum(a!=b for a,b in zip(seq,seq[1:]+seq[:1]))
def crossing_witness(seq):
 for p in combinations(range(len(seq)),4):
  if alternation(tuple(seq[i] for i in p))==4:
   return p
 return None
for n in range(3,10):
 min_sw=n*2
 for free in product((1,-1),repeat=n):
  s=tuple(i for x in free for i in (x,-x))
  min_sw=min(min_sw,alternation(s))
  assert crossing_witness(s) is not None
 assert min_sw==n+(n&1)
 print(n,'arcs: minimum sign switches',min_sw)
s=(1,-1,-1,1)
assert crossing_witness(s) is None

print('Two arcs need not force a crossing.')
def crossing(block1,block2):
 for a,b in combinations(block1,2):
  for c,d in combinations(block2,2):
   if a<c<b<d or c<a<d<b:return True
 return False
def partitions(n,bs=(),j=0):
 if j==n:
  yield bs
  return
 for i in range(len(bs)):
  b=bs[i]
  if b[0]%2!=j%2:continue
  bb=b+(j,)
  if any(crossing(bb,c) for k,c in enumerate(bs) if k!=i):continue
  yield from partitions(n,bs[:i]+(bb,)+bs[i+1:],j+1)
 yield from partitions(n,bs+((j,),),j+1)
for q in range(1,8):
 assert min(map(len,partitions(2*q)))==q+1
print('Exact monochromatic noncrossing component lower bound for 2,4,...,14 alternating points.')
print('Finite combinatorics only; the PDE and topology proof is analytic.')

