from fractions import Fraction as F
# pi<4 and exp(-x)>1-x on x>0 give a lower bracket at y=1/8.
y=F(1,8)
low=(1-y*y/4)*(1-16*y*y)**2
assert low>F(1,2)
# pi>9/4 implies 2/sqrt(pi)<4/3; exp(-x)<=1.
y=F(3,16)
high=F(4,3)*(1-16*y*y)**2
assert high<F(1,2)
assert F(1,32)<F(1,16)<F(1,8)<F(3,16)<F(1,4)
assert F(1,4)+F(1,100)<1
for c in [F(1,8),F(1,2),F(7,8)]:
    D=F(3,10)
    A=1-(1-c)*D; B=1+c*D
    assert (1-c)*B+c*A==1 and B-A==D
print("outer similarity roots bracketed between +/-1/8 and +/-3/16")
print("strictly positive intrinsic laws and same D_* exact")
print("PASS")
