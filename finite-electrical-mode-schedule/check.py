from itertools import product
def all_lines(v,d):
    ix=list(product((0,1),repeat=d)); z=dict(zip(ix,v))
    for j in range(d):
        for a in product((0,1),repeat=d-1):
            assert len(a)==d-1
            yield sum(z[a[:j]+(b,)+a[j:]] for b in (0,1))
for d in (1,2,3):
    count=2**d
    minima=min(sum(x!=0 for x in a) for a in product((-1,0,1),repeat=count)
              if any(a) and not any(all_lines(a,d)))
    assert minima==count
    print('rank',d,'minimum support',minima,'on the signed binary cube')
for J in (1,2,3,4):
    support=2**(J+1)
    grids=J+2
    assert 2**(grids-1)==support and 2**grids>support
    print('J',J,'mode settings', (J+1)*grids*support)
