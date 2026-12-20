from fractions import Fraction as F
from itertools import combinations

# Exhaust all possible known-label read sets in a series chain,
# then compare the exact lower/upper split, without trial approximation.
def K(c): return 1/sum(1/x for x in c)
flo=F(1,10); high=F(1)
lo=[high,*[flo]*6]; hi=[high]*7
bit=[True,False,True,True,False,True,False]
T=list(range(1,7)); A=[i for i in T if bit[i]]; B=[i for i in T if not bit[i]]
def upper(S): return K([flo if j in S else x for j,x in enumerate(hi)])
def lower(S): return K([high if j in S else x for j,x in enumerate(lo)])
for k in range(len(T)+1):
    exact=min(upper([i for i in S if not bit[i]])-lower([i for i in S if bit[i]]) for S in combinations(T,k))
    test=min(min(map(upper,combinations(B,b)))-max(map(lower,combinations(A,k-b))) for b in range(max(0,k-len(A)),min(len(B),k)+1))
    assert exact==test
    print('reads',k,'exact worst width',exact)

# Fractional soft-coefficient relaxed upper in series can be strictly worse
# than certifying the binary feasibility set; complementary analogue in parallel.
assert K([flo,high])==F(1,11)<K([F(11,20)]*2)==F(11,40)
assert F(4,11)<F(11,10)
print('PASS')
