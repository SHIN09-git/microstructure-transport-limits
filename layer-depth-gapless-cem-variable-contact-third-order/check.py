from fractions import Fraction as F
def mul(A,B):
    return [[sum(x*y for x,y in zip(a,b)) for b in zip(*B)] for a in A]
def sub(A,B):
    return [[x-y for x,y in zip(a,b)] for a,b in zip(A,B)]
def inv(A):
    a,b=A[0]; c,d=A[1]; D=a*d-b*c
    return [[d/D,-b/D],[-c/D,a/D]]
for N in (8,16,32,64):
    h=F(1,N); C=[[F(1),F(0)],[F(0),F(2)]]
    TT=[[1+h,h/2],[h/2,2+h]]
    K=[[h,h/2],[h/2,h]]
    R=mul(mul(K,inv(TT)),K)
    R2=mul(mul(K,inv(C)),K)
    A=sub(R2,R)
    assert A[0][0]>=0 and A[0][0]*A[1][1]>=A[0][1]**2
    assert max(abs(x) for row in A for x in row)<=4*h**3
    print(N,"exact PSD difference and cubic remainder")
print("PASS")
