from fractions import Fraction as Q
from itertools import product
from math import prod

denom = 2048
positions = tuple(2**j for j in range(8))
diffs = {(b-a) % denom for a, b in product(positions, repeat=2) if a != b}
assert len(diffs) == 56 and 0 not in diffs
cyc = sorted(diffs | {0}) + [denom]
mindiff = min(b-a for a,b in zip(cyc,cyc[1:]))
assert Q(mindiff,denom) > 4*Q(1,16384)
print('56 directed nonzero stage differences; minimum modular spacing', Q(mindiff,denom))

moduli = (3,3,3,5)
signs = list(product((-1,1), repeat=3))
privates = list(product(*(range(p) for p in moduli)))
for c in (0,1):
    pairs = [
        (tuple(s)+(prod(s)*(-1)**c,),u)
        for s,u in product(signs,privates)
    ]
    assert len(pairs)==1080
    # Target all-plus, private row all-zero; CRT translations give every row.
    hit = sum(all(p==0 and s==1 for p,s in zip(u,ss)) for ss,u in pairs)
    assert hit == 1-c
    print('c',c,'paired conditional all-high probability',Q(hit,1080))
for p in (3,5):
    fs=[]
    for stage, residue, wanted in product((0,1),range(p),(-1,1)):
        fs.append({(u,s) for u,s in product(range(p),(-1,1)) if (
            (stage==0 and u==residue) or (
                stage==1 and ((u==residue and s==wanted) or
                (u==(residue+1)%p and s==-wanted))
            )
        )})
    bound = max(abs(sum(s for _,s in a & b))/Q(2*p) for a,b in product(fs,repeat=2))
    assert bound == Q(1,2*p)
    print('p',p,'exact conjunction Fourier bound',bound)
print('exact total-variation multiplier on gate-stage volume',Q(128,1080))
