from fractions import Fraction as F
def mat(A,B):
    return [[sum(x*y for x,y in zip(r,c)) for c in zip(*B)] for r in A]
def inv(A):
    a,b=A[0]; c,d=A[1]; D=a*d-b*c
    return [[d/D,-b/D],[-c/D,a/D]]
eta=F(1,7)
A=[[eta,F(1,200)],[F(-1,100),eta]]
I=inv(A)
assert mat(A,I)==[[1,0],[0,1]]
R=[[F(1,64),F(-1,80)],[F(1,70),F(1,93)]]
assert mat(A,mat(I,R))==R
c=[F(1,3),F(2,7)]
f=[F(9,10),F(11,10)];g=[F(8,9),F(9,8)]
F1=[F(3),F(4)];F2=[F(5),F(6)];H=F(1,200)
U=[x*t+H*k for x,t,k in zip(c,f,F1)]
V=[x*t+H*k for x,t,k in zip(c,g,F2)]
diff=sum(u/p-v/q for u,v,p,q in zip(U,V,f,g))/2
assert diff==H*sum(x/p-y/q for x,y,p,q in zip(F1,F2,f,g))/2
print("exact low normalization, high leakage nulling, and unequal-current common-contact cancellation pass")
print("PASS")
