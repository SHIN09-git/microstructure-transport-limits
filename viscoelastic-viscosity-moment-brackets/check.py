from fractions import Fraction as F
a,b,omega=F(1),F(4),F(2)
actual=[(F(3,2),F(1,2)),(F(3),F(1,2))]
D=lambda r:r*r+omega*omega
mom=[sum(w*r**j/D(r) for r,w in actual) for j in range(3)]
def wt(x,y):
 return [(x,(mom[1]-y*mom[0])/(x-y)),(y,(mom[1]-x*mom[0])/(y-x))]
GA=[(mom[1]/mom[0],mom[0])]
LO=wt(a,b)
left=(mom[2]-a*mom[1])/(mom[1]-a*mom[0])
right=(mom[2]-b*mom[1])/(mom[1]-b*mom[0])
RL,RR=wt(a,left),wt(right,b)
models=[[(r,w*D(r)) for r,w in rows] for rows in (GA,RR,RL,LO)]
obs=lambda rows:tuple(sum(w*k(r) for r,w in rows) for k in (lambda r:omega*omega/D(r),lambda r:omega*r/D(r)))
for rows in models:
 assert all(a<=r<=b and w>0 for r,w in rows)
 assert obs(rows)==obs(actual)
assert all(sum(w for _,w in rows)==1 for rows in models[1:3])
for k in map(F,(0,1,5)):
 pred=lambda rows:sum(w/(r+k) for r,w in rows)
 g0,r0,r1,l1=map(pred,models)
 assert g0<r0<pred(actual)<r1<l1
 print('discount',k,'unconstrained-total interval',g0,l1,'known-total interval',r0,r1)
print('PASS')
