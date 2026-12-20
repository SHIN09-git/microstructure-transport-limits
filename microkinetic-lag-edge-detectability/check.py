from fractions import Fraction as F
def mat(b,a):return [[-a-b,a,b],[a,-a-b,b],[b,b,-2*b]]
def mv(A,v):return [sum(a*b for a,b in zip(row,v)) for row in A]
b=F(3,7); eta=F(1,30); a=b*eta
for c in [F(0),a,b]:
    A=mat(b,c)
    assert mv(A,[1,1,1])==[0]*3
    assert mv(A,[1,-1,0])==[-b-2*c,b+2*c,0]
    assert mv(A,[1,1,-2])==[-3*b,-3*b,6*b]
assert mat(b,0)[0][1]==0 and mat(b,a)[0][1]>0
assert F(7,10)**2-F(1,20)>F(1,4)
assert F(3,10)<(F(3,4)-F(1,20))**2
print("rate gap",2*a,"maximum rate",3*b)
print("common modes and adaptive lag acceptance checks pass")
