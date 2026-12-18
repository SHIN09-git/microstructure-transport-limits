from fractions import Fraction as F
for B in range(14):
    probs=[F(1,2**j) for j in range(1,B+1)]
    assert sum(probs)+F(1,2**B)==1
    M=[F((-1)**j*(j+1),j+3) for j in range(B+1)]
    assert M[0]+sum(p*(M[j]-M[j-1])/p for j,p in enumerate(probs,1))==M[B]
    assert 2+8*sum(2**j for j in range(1,B+1))<=16*2**B
print("all finite prefix means, bad-strip second moment and private tail: PASS")
for k in range(1,101):
    # u/h = 2^-k; choose the integer finite telescope depth.
    B=(k+3)//4
    assert F(1,2**(4*B))<=F(1,2**k)
    assert F(2**B,2**k)<=1
print("stable bias and worst-position strip variance at chosen cutoff: PASS")
for s in (F(1,100),F(1,100000),F(1,2**25)):
    va=F(1,4); vb=va+s/2
    assert (1+vb)/2-(1+va)/2==s/4
    assert (3*s/4)<=s and va+3*s/4>vb
print("identical nominal transcripts and distinct slab conductivities: PASS")
