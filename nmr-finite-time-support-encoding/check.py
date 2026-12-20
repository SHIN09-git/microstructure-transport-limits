from fractions import Fraction as F
V=[(F(0),F(0)),(F(2),F(0)),(F(3),F(1)),(F(1),F(4)),(F(-1),F(2))]
def s(k):
    return max(sum(a*b for a,b in zip(k,x)) for x in V)
def H(k):
    x,y=k
    return s((x,0))+s((0,y))+s((-x,-y))
nx,ny=H((1,0)),H((0,1))
cx=(s((1,0))-s((-1,0)))/2
cy=(s((0,1))-s((0,-1)))/2
for x in range(-7,8):
 for y in range(-7,8):
    assert H((-x,-y))-(nx*abs(x)+ny*abs(y))/2==s((x,y))-cx*x-cy*y
print('exact finite-time orthogonal split support reconstruction on rational polygon: PASS')
