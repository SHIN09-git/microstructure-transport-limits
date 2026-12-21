from collections import defaultdict
from fractions import Fraction as F
U=[(F(0),F(0)),(F(1,5),F(-2,7)),(F(3,11),F(1,9)),(F(-3,13),F(2,7))]
tau=F(1,128); r=(F(1,13),F(1,17))
rows=[]
for M in range(2**len(U)):
    jumps=[i for i in range(len(U)) if M>>i&1]
    x=sum(tau*2**i*U[i][0] for i in jumps); y=sum(tau*2**i*U[i][1] for i in jumps)
    z=sum(tau*2**i for i in jumps)
    s=(-1)**len(jumps)
    rows += [(x,y,z,s),(x+r[0],y+r[1],z,-s)]
assert len({z for x,y,z,s in rows})==2**len(U)
for a,b in U:
    signed=defaultdict(int)
    for x,y,z,s in rows:signed[(x-a*z,y-b*z)] += s
    assert all(t==0 for t in signed.values())
axis=defaultdict(int)
for x,y,z,s in rows: axis[z]+=s
assert all(t==0 for t in axis.values())
print('rational tilt projections with exact signed cancellation',len(U))
print('separated depths, two caps each',len(axis))
print('complete axial marginal cancellation PASS')
