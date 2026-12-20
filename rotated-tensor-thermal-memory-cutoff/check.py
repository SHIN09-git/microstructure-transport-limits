from fractions import Fraction as F
for s in (F(-9,10),F(-1,2),F(0),F(1),F(10)):
    d=1/(1+s)
    A,B,c=3+d,1+d,2+d
    assert A*c-B*B>0
    h=A-B*B/c
    assert h==F(5,2)+1/(4*(s+F(3,2)))
x=F(1)
hm=lambda x:F(5,2)+1/(4*(F(3,2)-x))
hp=lambda x:1/(4*(F(3,2)-x)**2)
assert hm(x)-x*hp(x)==2 and x/hm(x)==F(1,3)
A=((3,1),(1,2)); M=((1,1),(1,1))
def mm(a,b): return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(2)) for j in range(2)) for i in range(2))
assert mm(A,M)!=mm(M,A)
print("off-diagonal Schur complement and endpoint derivative verified; cutoff 1/3")
