from fractions import Fraction as F
J=((-2,1),(-4,1))
Q=((F(19,4),F(-9,4)),(F(-9,4),F(7,4)))
assert Q[0][0]>0 and Q[0][0]*Q[1][1]-Q[0][1]**2>0
for i in range(2):
    for j in range(2):
        assert sum(J[k][i]*Q[k][j]+Q[i][k]*J[k][j] for k in range(2))==-(i==j)
for e in [F(1,3),F(1),F(2)]:
    for t in [F(1,100),F(3,5),F(1)]:
        A=e*t; B=e*t*t/2; C=e*t**3/3
        D=C-B*B/A; U=t*A-B
        d=e*(t-B/A)**2/(t*t); u=U/(t*t); aa=A/t
        assert D/t**3==e/12 and d==e/4
        assert aa-2*u==0 and d*(aa/u)**2-aa==0
assert Q[0][0]*Q[1][1]-Q[0][1]**2==F(13,4)
print("positive Lyapunov matrix determinant 13/4, identity J^T Q+QJ=-I")
print("normalized bending trace and endpoint equations verified")
print("PASS")
