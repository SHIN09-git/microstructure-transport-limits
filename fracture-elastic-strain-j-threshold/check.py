from fractions import Fraction as Q
# Integral of sin(a theta) sin(theta) from -pi to pi, for half-integer a.
def sin_halfpi(x):
    k=2*x
    assert k.denominator==1
    return (0,1,0,-1)[int(k)%4]
def f(a):
    return Q(sin_halfpi(a-1),a-1)-Q(sin_halfpi(a+1),a+1)
assert f(Q(3,2))==Q(8,5)
assert f(Q(1,2))==Q(8,3)
assert f(Q(3,2))-f(Q(1,2))/2==Q(4,15)
for p,k in [(3,-1),(4,0),(5,1)]:
    u=Q(1,2)-Q(2,p)
    assert (u>0)-(u<0)==k
print('exact unchanged-face Mode III contour shift and critical L4 exponent: PASS')
