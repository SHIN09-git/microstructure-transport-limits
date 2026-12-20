from fractions import Fraction as F
r1=[(F(5,12),F(3,2))];r2=[(F(5,12),F(6))]
k1=[(F(7,36),F(3,2)),(F(26,7),F(14))]
k2=[(F(115,36),F(6)),(F(5,7),F(7,2))]
def C(s,b,x):return b+sum(v*s/(s+q) for v,q in x)
for p,q in [(r1,k1),(r2,k2)]:
 assert all(a>0 and r>0 for a,r in p+q)
 assert F(5,6)+sum(x for x,_ in p)==F(5,4)
 assert F(85,126)+sum(x for x,_ in q)==F(55,12)
 for s in map(F,range(20)):
  G=C(s,F(5,6),p);K=C(s,F(85,126),q);H=K+G/3
  assert 1/G+1/H==(s+F(3,2))*(s+6)/((s+1)*(s+4))
G1,G2=[C(F(1),F(5,6),j) for j in [r1,r2]]
assert (G1,G2)==(F(1),F(25,28))
print('shared G plateaux 5/6 and 5/4; K plateaux 85/126 and 55/12')
print('normalized s=1 shear 1 vs 25/28; same indentation modulus 16/7')
print('PASS')
