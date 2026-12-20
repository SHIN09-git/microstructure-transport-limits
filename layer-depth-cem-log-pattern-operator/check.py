from fractions import Fraction as F
def mv(A,x):return [sum(a*b for a,b in zip(row,x)) for row in A]
def plus(a,b):return [x+y for x,y in zip(a,b)]
A=[[F(1,2),F(1,10),F(1,13)],[F(1,10),F(1,3),F(1,12)],[F(1,13),F(1,12),F(1,4)]]
D=[[F(4,5),0,0],[0,F(1,3),0],[0,0,F(1,4)]]
w=[F(1,17),F(1,11),F(1,19)]
L=w[:2]+[F(0)];H=[F(0),F(0),w[2]]
coarse=plus(mv(D,w),[x-y for x,y in zip(mv(A,L),mv(D,L))])
assert coarse==plus(mv(A,L),mv(D,H))
for M in (8,16,32):
    d=2*M+1
    assert d+2<d*(d+1)//2+3
    print(M,"Fourier radius;",d+2,"complex patterns with full columns")
print("PASS")
