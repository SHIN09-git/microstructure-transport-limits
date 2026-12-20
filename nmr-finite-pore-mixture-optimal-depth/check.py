from itertools import product,combinations
for n in range(1,10):
    words=list(product([0,1],repeat=n))
    ev=[w for w in words if sum(w)%2==0]
    od=[w for w in words if sum(w)%2==1]
    assert len(ev)==len(od)==2**(n-1)
    for d in range(n):
        for J in combinations(range(n),d):
            assert sum(all(w[j] for j in J) for w in ev)==sum(all(w[j] for j in J) for w in od)
    assert sum(all(w) for w in ev)!=sum(all(w) for w in od)
print('exact equal-volume parity construction Boolean moments and pulse gap: PASS')
