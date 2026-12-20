from fractions import Fraction as F
from math import log1p

def M(a,b,c,d): return ((F(a),F(b)),(F(c),F(d)))
I=M(1,0,0,1)
Z=M(0,0,0,0)
def add(A,B): return tuple(tuple(x+y for x,y in zip(a,b)) for a,b in zip(A,B))
def minus(A,B): return add(A,tuple(tuple(-x for x in row) for row in B))
def prod(A,B): return tuple(tuple(sum(x*y for x,y in zip(a,b)) for b in zip(*B)) for a in A)
def inv(A):
    (a,b),(c,d)=A
    x=a*d-b*c
    return M(d/x,-b/x,-c/x,a/x)
ee=[M(1,F(1,9),0,F(5,4)),M(F(9,10),0,F(1,32),1),M(F(3,4),0,F(1,5),1)]
tt=[M(1,F(1,8),0,F(6,5)),M(F(11,12),0,F(1,30),1),M(F(4,5),0,F(1,6),1)]
E,H,N=I,I,Z
for T,S in zip(tt,ee):
    N=add(prod(prod(T,N),inv(S)),prod(minus(T,S),inv(S)))
    E,H=prod(S,E),prod(T,H)
    assert N==minus(prod(H,inv(E)),I)
print('three relative-product steps verify exactly')
for q in (0,.001,.1,1,10,100,10000):
    a=1+log1p(q)
    b=log1p(1+q)
    assert a/2<=b<=a
print('all seven two-regime count scales agree within factor two')
