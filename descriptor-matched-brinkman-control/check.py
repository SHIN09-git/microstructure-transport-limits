from fractions import Fraction as F
for z in (F(1,10),F(1,100),F(1,1000),F(1,10000)):
    a=1-F(3,2)*z+z**3/2
    b=1-F(5,2)*z**3+F(3,2)*z**5
    c=1-3*z+2*z**3
    d=-1-5*z**3+6*z**5
    det=a*d-b*c
    X=(d/2-b)/det
    Y=(a-c/2)/det
    A=z*X/2+3*z**3*Y/2
    B=-3*z*X/2-5*z**3*Y/2
    C=z*X
    D=z**3*Y
    assert A+B+C+D==0 and 4*A+2*B+C-D==0
    assert A*z**4+B*z*z+C*z+D/z==z*z/2
    assert 4*A*z**3+2*B*z+C-D/z**2==z
    assert 2*(12*A+2*B+2*D)-(20*A+2*C)==-6*C
    assert 0<X-F(3,4)<3*z
    print(z,"annular capacity / (6 pi r)",format(float(F(4,3)*X),".9f"))
# rank-one probe directions e1,e2,e3,(e1+e2),(e1+e3),(e2+e3)
V=[[1,0,0,0,0,0],[0,1,0,0,0,0],[0,0,1,0,0,0],
   [1,1,0,1,0,0],[1,0,1,0,1,0],[0,1,1,0,0,1]]
assert all(V[i][i]==1 for i in range(6)) and all(V[i][j]==0 for i in range(6) for j in range(i+1,6))
print("six independent Stokes Gram probe coordinates: determinant 1 before rescaling")
