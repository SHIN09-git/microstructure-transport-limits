from fractions import Fraction as F
from math import comb
A=((1,1,F(1,4)),(3,1,F(1,4)),(2,2,F(1,2)))
B=((1,2,F(1,4)),(3,2,F(1,4)),(2,1,F(1,2)))
def E(P, f):
    return sum(w*f(l,a) for l,a,w in P)
def pol(P,n,c):
    return sum(F(comb(n,j))*(-1)**(n-j)*c**j*E(P,lambda l,a:l**(n-j+1)*a**(j+2)) for j in range(n+1))
for c in [F(1,2),F(1),F(4),F(11,7)]:
    for P in [A,B]:
        for n in range(9):
            assert pol(P,n,c)==E(P,lambda l,a:l*a*a*(c*a-l)**n)
    assert E(A,lambda l,a:l*a)==E(B,lambda l,a:l*a)
    assert pol(A,0,c)==pol(B,0,c)
    assert 3*c*c*(pol(A,1,c)-pol(B,1,c))==F(9,2)*c*c
print("synthetic marginal equality and first-two-coefficient blind spot")
for idx in [0,1]:
    assert {x:sum(row[-1] for row in A if row[idx]==x) for x in {r[idx] for r in A}} == {x:sum(row[-1] for row in B if row[idx]==x) for x in {r[idx] for r in B}}
print("first distinguishing coefficient: +9 c^2 / 2")
print("moment polynomial checked through degree 8 at four rational controls")
