from fractions import Fraction as F

def mul(A,B): return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def inv(A):
    (a,b),(c,d)=A
    D=a*d-b*c
    return ((d/D,-b/D),(-c/D,a/D))
def T(a,r):
    c=(r+1/r)/2; s=(r-1/r)/2
    return ((c,s/a),(s*a,c))
J=((1,0),(0,-1))
Q=T(F(2),F(4,3)); U=T(F(1),F(5,4)); W=T(F(3),F(3,2))
P=mul(W,mul(U,Q)); rev=mul(Q,mul(U,W))
assert rev==mul(J,mul(inv(P),J))
assert rev==((P[1][1],P[0][1]),(P[1][0],P[0][0]))
X=mul(U,mul(Q,U))
assert X[0][0]==X[1][1] and mul(J,mul(inv(X),J))==X
print('rational reversals preserve a balanced transfer exactly')
for left,right in ((F(1,13),F(2,19)),(F(3,25),F(7,22)),(F(19,23),F(1,6))):
    mass=(left+right)/2
    nodes=(-left,0,right)
    second=(1/left/mass, -(1/left+1/right)/mass, 1/right/mass)
    assert sum(second)==sum(x*v for x,v in zip(nodes,second))==0
    assert sum(x*x*v for x,v in zip(nodes,second))==2
    # For affine R(s)=c+ds, hat pairing is d, and equals scaled right-minus-left interval averages.
    c,d=F(11,7),F(-5,13)
    avgleft=c-d*left/2; avgright=c+d*right/2
    assert (avgright-avgleft)/mass==d
print('irregular-grid hats use only three node values and the signed difference of two cell averages')
