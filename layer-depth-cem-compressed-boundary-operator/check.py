from fractions import Fraction as F
# Real and imaginary components of a rational complex symmetric operator.
A=[[F(2,3),F(-1,7),F(3,11)],[F(-1,7),F(1,3),F(-2,7)],[F(3,11),F(-2,7),F(1,5)]]
B=[[F(3,4),F(2,7),F(1,8)],[F(2,7),F(-1,9),F(3,13)],[F(1,8),F(3,13),F(2,3)]]
for H in (A,B):
    def q(v):return sum(x*y*H[i][j] for i,x in enumerate(v) for j,y in enumerate(v))
    n=len(H); es=[[F(i==j) for j in range(n)] for i in range(n)]
    for i in range(n):
        for j in range(i+1,n):
            b=[x+y for x,y in zip(es[i],es[j])]
            assert (q(b)-q(es[i])-q(es[j]))/2==H[i][j]
for M in (8,16,32):
    d=2*M+1; ct=2+d+d*(d-1)//2+1
    assert ct==3+d*(d+1)//2 and ct<=(d+1)**2
    print(M,"Fourier radius;",ct,"complex patterns including calibration")
print("PASS")
