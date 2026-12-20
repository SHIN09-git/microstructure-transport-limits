from fractions import Fraction as Q
def seq(A,B,r,s,n):
    return [A*r**k+B*s**k for k in range(n)]
def recover(a,b): # u*a1-v*a0=a2, u*b1-v*b0=b2
    d=-a[1]*b[0]+b[1]*a[0]
    assert d
    return (-a[2]*b[0]+b[2]*a[0])/d,(a[1]*b[2]-b[1]*a[2])/d
r,s=Q(2,3),Q(8,5)
A,B=Q(7,3),Q(3,8)
yy=seq(A,B,r,s,4)
zz=seq(A*2,B*4,r,s,3)
assert recover(yy,zz)==(r+s,r*s)
same=seq(A*3,B*3,r,s,4)
assert same[1]*yy[0]==same[0]*yy[1]
assert recover(yy[:3],yy[1:])==(r+s,r*s)
assert recover(same[:3],same[1:])==(r+s,r*s)
assert yy[0]*yy[2]-yy[1]**2==A*B*(r-s)**2
print('exact three-by-two and four-plus-two reciprocal-wait recurrence: PASS')
