from fractions import Fraction as F
A=[[F(1),F(0)],[F(0),F(1)]]
def T(x):return list(map(list,zip(*x)))
def mul(x,y):return [[sum(a*b for a,b in zip(r,c)) for c in zip(*y)] for r in x]
for h in (F(1,10),F(-2,7),F(4,13)):
 B=[[F(1),h],[F(0),F(1)]]
 C=[[F(1),-h],[F(0),F(1)]]
 Anew=mul(B,T(B))
 assert Anew!=A and mul(mul(C,Anew),T(C))==A
 p=[F(2,7),F(1,5)]
 g=lambda p:[2*p[0],-2*p[1]]
 back=[p[0]-h*p[1],p[1]]
 assert g(p)!=g(back)
print('Unit-Jacobian shears preserve two affine-drive power matrices, but not an independent third gradient descriptor.')
for a,b,c in [(F(2),F(-1,5),F(1)),(F(1,2),F(0),F(7))]:
 H=[[a,b],[b,c]]
 B=[[c,F(1)],[F(1),-(a*c+2*b)/c]]
 pairing=sum(H[i][j]*B[i][j] for i in range(2) for j in range(2))
 assert pairing==0 and B[0][0]*B[1][1]-B[0][1]**2<0
print('Exact elliptic-trace-free Hessian fixtures have negative determinant as expected.')

def det(A):return A[0][0]*A[1][1]-A[0][1]*A[1][0]
def inv(A):
 d=det(A);assert d
 return [[A[1][1]/d,-A[0][1]/d],[-A[1][0]/d,A[0][0]/d]]
for H in ([[F(2),F(1,3)],[F(1,3),F(5)]],[[F(7,5),F(-5,7)],[F(-5,7),F(2)]]):
 Z=[[F(1),F(1,3)],[F(2,5),F(3)]]
 B=[[H[1][1],F(1)],[F(1),-(H[0][0]*H[1][1]+2*H[0][1])/H[1][1]]]
 C=mul(B,Z)
 X=mul(mul(inv(Z),H),T(inv(Z)))
 Y=mul(mul(inv(C),inv(H)),T(inv(C)))
 k=X[0][0]/Y[0][0]
 assert k>0 and X==[[k*x for x in row] for row in Y]
print('Exact tensor-normalization recovery up to a positive scalar, in two rational nonisotropic fixtures.')
print('Local affine arithmetic only; the finite-contact construction and gauge argument are analytic.')
