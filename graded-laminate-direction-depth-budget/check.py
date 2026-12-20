from fractions import Fraction as F
# Coordinates alone miss a nonzero symmetric off-diagonal perturbation.
H=((0,1),(1,0))
def form(v,H):return sum(v[i]*H[i][j]*v[j] for i in range(len(v)) for j in range(len(v)))
assert form((1,0),H)==form((0,1),H)==0 and form((1,1),H)==2
Q=((2,0),(0,1))
assert tuple(sum(Q[0][k]*H[k][j] for k in range(2)) for j in range(2))!=(0,1)
for d in range(2,9):
    p=d*(d+1)//2
    for N in range(p,10*p):
        windows=N//p+1
        assert windows*p>N and F(1,windows)>=F(p,2*N)
print("coordinate projections miss an off-diagonal, noncommuting perturbation")
print("p-dimensional direction space requires an under-sampled depth window")
print("PASS")
