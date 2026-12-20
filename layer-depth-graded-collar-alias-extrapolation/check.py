from fractions import Fraction as F
def enclosure(N,p,J=64):
    lo=sum(F(1,(j*N+e)**p) for j in range(1,J+1) for e in (-1,1))
    # Finite omitted terms bounded by 2 sum_{j>J}(N(j-1/2))^{-p}.
    up=lo+F(2,p-1)/N**p/F(2*J-1,2)**(p-1)
    return lo,up
for N in (8,16,32):
    # columns scaled by base N; compare ratios through positive intervals
    R={}
    for p in (3,4):
        A,B=enclosure(N,p); C,D=enclosure(2*N,p)
        R[p]=(C/B,D/A)
    assert R[4][1]<R[3][0]
    print(N,"nonzero two-grid secondary alias certified")
# Limiting determinant for columns [1,8^-j,16^-j], j=0,1,2.
a,b=F(1,8),F(1,16)
det=(a-1)*(b-1)*(b-a)
assert det==-F(105,2048)
print("limiting normalized determinant",det)
print("PASS")
