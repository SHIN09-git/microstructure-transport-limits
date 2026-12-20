from collections import defaultdict
from fractions import Fraction as Q
v,w=(1,2),(2,-1)
u,r=(-2,1),(1,2)
atoms=defaultdict(int)
for iv,c in [(-1,1),(0,-2),(1,1)]:
    for iw,d in [(-1,1),(0,-2),(1,1)]:
        atoms[tuple(iv*a+iw*b for a,b in zip(v,w))]+=c*d
assert atoms.pop((0,0))==4
assert sum(c>0 for c in atoms.values())==sum(c<0 for c in atoms.values())==4
for a in (u,r):
    fiber=defaultdict(lambda:[0,0])
    for x,c in atoms.items():
        beta=sum(i*j for i,j in zip(a,x))
        for i in range(2):
            fiber[beta][i]+=c*x[i]
    assert all(g==[0,0] for g in fiber.values())
assert any(sum(c*x[i]*Q(2)**x[0]*Q(3)**x[1] for x,c in atoms.items())!=0 for i in range(2))
print('two exact oblique drive aliases with two positive modes per spectrum: PASS')
