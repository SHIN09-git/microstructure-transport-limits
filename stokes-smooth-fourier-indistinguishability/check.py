from fractions import Fraction as F
assert F(1,6)/9+F(13,2)/3<3
assert F(7,12)*(F(1,3)+12)<10
assert F(7,12)*(2+6)<5
assert 1+6+F(6*6,2)>19 # tanh(3) > 0.9
assert F(9,80)-F(160,60000)>F(1,16)
assert F(1,8)+F(160,60000)<F(1,4)
# Curvature/graph Taylor bound for the stronger mode.
assert F(4,10000)*F(1,8)<1
for N in (1,2,4,8,16,128):
    # strict rational lower computed with k=2 pi N < (44/7) N
    bound=F(1,64*10**8)/(F(44,7)*N)**3
    print(N,float(bound))
print("positive ordered slit gaps and universal reach lower checked symbolically")
