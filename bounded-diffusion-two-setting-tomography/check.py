from fractions import Fraction as F
def combine(*terms):
 z={}
 for b,w,rows in terms:
  for t,m in rows.items():z[b*t]=z.get(b*t,F(0))+w*m
 return {t:m for t,m in z.items() if m}
def model(s,l,r):
 s=s.copy()
 return combine((1,1,s),(2/r,2*r,l),(1/r,-r,l))
A=({F(1):F(1)},{F(1):F(1)})
B=({F(2):F(2)}, {})
ref=model(*A,F(1))
assert ref==model(*B,F(1))
for r in map(F,('1/3','1/2','2','3')):
 z=model(*A,r); zz=model(*B,r)
 assert z!=zz and sum(z.values())-sum(zz.values())==r-1
 print('ratio',r,'altered effective mass gap',sum(z.values())-sum(zz.values()))
print('PASS')
