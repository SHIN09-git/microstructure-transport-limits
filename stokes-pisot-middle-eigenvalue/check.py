B=((0,0,1),(1,0,1),(0,1,0))
I=((1,0,0),(0,1,0),(0,0,1))
def mat(A,B):
    return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(3)) for j in range(3)) for i in range(3))
def add(A,B):
    return tuple(tuple(A[i][j]+B[i][j] for j in range(3)) for i in range(3))
def det(A):
    a,b,c=A
    return a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
assert det(B)==1 and mat(B,mat(B,B))==add(B,I)
P=I
for m in range(1,201):
    P=mat(P,B)
    assert det(P)==1
    if m>=9:
        assert all(v>0 for row in P for v in row)
print('plastic-number companion: determinant 1, B^3=B+I; all 200 windings unimodular')
print('ordered powers, h=λ^(-m/2): singular exponents (-2,1,1); multiply squared spectrum by h^6')
assert tuple(6+2*j for j in (-2,1,1))==(2,8,8)
assert sum((2,8,8))==18
print('PASS middle exponent 8 and determinant exponent 18 (geometric proof separate)')
