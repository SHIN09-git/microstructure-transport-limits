from fractions import Fraction as F
N=14
rows=[F(2**i,2**(N+3)) for i in range(N)]
b=F(1,3)
def dist(t):
    return min(t%1,(-t)%1)
sep=min(dist(b-y+z) for y in rows for z in rows)
assert sep>0
gaps=[rows[i+1]-rows[i] for i in range(N-1)]+[1+rows[0]-rows[-1]]
assert len(set(gaps))==N
for k in (20,24,28):
    R=F(1,2**k)
    r=R**2
    assert 4*R<sep
    assert 4*r<R/32
    assert F(1,2)*R+F(1,16)*R<R and F(1,2)*R-F(1,16)*R>r
print('generic two-probe displacements and asymmetric circular spacing: PASS')
print('guard widths and all-strong annulus have the requisite scale separation')
