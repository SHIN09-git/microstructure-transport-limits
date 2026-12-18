from fractions import Fraction as F
from math import log

# Dyadic distance shell majorant. Use scaled-integer weights so the
# address-product checks are exact (no floating numerical certificate).
for M in (8,32,128):
    Q=1 << M
    def w(j,c):
        d=abs(j-c)
        d=min(d,M-d)
        return Q>>d
    for shift in (0,1,M//3):
        assert sum(w(j,shift) for j in range(M))<3*Q
        assert sum(w(j,shift)**2 for j in range(M))<2*Q*Q
    weights=[0]*(M*M)
    for i in range(12):
        wy=[w(j,(7*i)%M)**2 for j in range(M)]
        wz=[w(j,(3*i+5)%M)**2 for j in range(M)]
        for u in range(M):
            for v in range(M):
                weights[u*M+v]+=wy[u]*wz[v]
    assert sum(weights)<48*Q**4
    assert sum(v>=Q**4 for v in weights)<48
    print(f"M={M:3}: summed soft diagnostic weights <48, all-address average <48/M^2")
R=1e-6
for sig in (R, 10*R,100*R,1000*R):
    left=sig/R**2*log(1/sig)
    right=(sig/R)**4
    print(f"sigma/R={sig/R:7.0f}: stripe proxy {left:12.3e}, gate proxy {right:12.3e}")
# Exact toy arithmetic: separate xz and xy contributions plus a signed,
# jointly supported term, under independent nontrivial circular blur.
K=[F(1,2),F(1,3),F(1,6)]
H=[F(0),F(1),F(0)]
V=[F(1),F(0),F(0)]
J=[[F(0),F(-1),F(0)],[F(1),F(0),F(0)],[F(0),F(0),F(0)]]
def blur(A,y,z):
    return sum(K[i]*K[j]*A[(y+i)%3][(z+j)%3] for i in range(3) for j in range(3))
phase=[[H[z]+V[y]+J[y][z] for z in range(3)] for y in range(3)]
assert all(p in (0,1) for row in phase for p in row)
p=F(2,5);g=1-2*p
report=[[p+g*blur(phase,y,z) for z in range(3)] for y in range(3)]
interaction=[[g*blur(J,y,z) for z in range(3)] for y in range(3)]
def cross(A,a,b,c,d):return A[a][c]-A[b][c]-A[a][d]+A[b][d]
assert all(cross(report,a,b,c,d)==cross(interaction,a,b,c,d) for a in range(3) for b in range(3) for c in range(3) for d in range(3))
print("All 81 exact blurred four-location checks remove two stripe means and the unknown baseline.")
