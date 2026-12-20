from fractions import Fraction as F
l,h=F(5,4),F(2)
def sec(z):return (h-z)/(h-l)*l*l + (z-l)/(h-l)*h*h
for j in range(1,30):
 z=F(1)+F(j,14)
 assert z*z-sec(z)==(z-l)*(z-h)
# Matrix reciprocal determinant in dimension two, using a non-diagonal example.
M=[[F(3),F(1,5)],[F(1,5),F(4,3)]]
def det(m):return m[0][0]*m[1][1]-m[0][1]*m[1][0]
R=[[v/det(M) for v in row] for row in M]
assert det(R)*det(M)==1
print("exact secant deficit and planar reciprocal determinant identities")
print("PASS")
