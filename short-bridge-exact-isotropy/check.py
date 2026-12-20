from itertools import product
eye=[tuple(int(i==j) for i in range(3)) for j in range(3)]
tets=[s for s in product((-1,1),repeat=3) if s[0]*s[1]*s[2]==1]
def a(n): return n[0]**2-n[1]**2
def b(n): return 2*n[0]*n[1]
assert sum(a(n)**2 for n in eye)==2 and not any(map(b,eye))
assert sum(b(n)**2 for n in tets)==16 and not any(map(a,tets))
assert all(sum(n[i]*n[j] for n in tets)==4*(i==j) for i in range(3) for j in range(3))
print("axis A/B squared: 2 0; tetra A/B squared, unnormalized: 0 16")
print("tetra second moment: 4 I; upper and lower switch conditions hold")
