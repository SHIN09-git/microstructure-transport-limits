from fractions import Fraction as F
from itertools import product
def T(A):return list(map(list,zip(*A)))
def mul(A,B):return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def add(A,B):return [[x+y for x,y in zip(a,b)] for a,b in zip(A,B)]
def scale(A,c):return [[x*c for x in a] for a in A]
def sub(A,B):return add(A,scale(B,-1))
def tr(A):return sum(A[i][i] for i in range(2))
def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def inv(A):return scale([[A[1][1],-A[0][1]],[-A[1][0],A[0][0]]],1/det(A))
def pos(A):return A==T(A) and A[0][0]>=0 and A[1][1]>=0 and det(A)>=0
R=[[F(4),F(1)],[F(1),F(3)]]
M=[[F(2),F(1)],[F(0),F(1)]]
B=[[[F(1,2),F(1,2)],[F(1,2),F(1,2)]],[[F(3,4),F(-1,4)],[F(-1,4),F(1,4)]]]
A=[[[F(1,6),F(-1,6)],[F(-1,6),F(1,3)]],[[F(1,8),F(1,16)],[F(1,16),F(1,10)]]]
assert mul(B[0],B[1])!=mul(B[1],B[0])
T0=mul(inv(R),T(M));L=mul(M,T0)
for c,d in product(range(11),repeat=2):
    w=[F(c,10),F(d,10)]
    S=sub(R,add(scale(B[0],w[0]),scale(B[1],w[1])))
    invS=inv(S);L1=mul(mul(M,invS),T(M))
    H=add(scale(A[0],1-w[0]),scale(A[1],1-w[1]))
    E=add(H,sub(L1,L));assert pos(E)
    for q in (F(1),F(13,10),F(3,2)):
        V=scale(T0,q);Q=sub(V,T0)
        pen=mul(mul(T(Q),R),Q)
        VB=[mul(mul(T(V),X),V) for X in B]
        Y=sub(add(H,add(scale(VB[0],w[0]),scale(VB[1],w[1]))),pen)
        assert pos(sub(E,Y))
        assert tr(E)>=sum(min(tr(a),tr(b)) for a,b in zip(A,VB))-tr(pen)
print('exact noncommuting matrix tangent and trace certificates',121*3)
print('PASS')
