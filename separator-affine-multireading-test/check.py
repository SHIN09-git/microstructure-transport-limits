
from fractions import Fraction as F
M,a,b,c=F(1),F(1,4),F(9,50),F(7,50)
def moments(M,a,b,c):
    return M+9*c-2*b, 12*c-4*b, 16*c-8*b, F(8,3)*(a+8*c-6*b)
z0,z1,z2,z3=moments(M,a,b,c)
assert (z0,z1,z2,z3)==(F(19,10),F(24,25),F(4,5),F(58,75))
assert z0-F(5,4)*z1+F(3,8)*z2==M
assert z1-F(5,4)*z2+F(3,8)*z3==a
assert z1/2-3*z2/8==b and z1/4-z2/8==c
assert c/(F(1,4))> (b-c)/(F(1,4))>(a-b)/(F(1,2))
assert (z0-z1)*(z2-z3)-(z1-z2)**2==F(-1,1875)
h=F(8,47)
def witness(*v):
    Z=moments(*v)
    return h*h*Z[0]-(2*h+h*h)*Z[1]+(1+2*h)*Z[2]-Z[3]
val=witness(M,a,b,c)
assert val==F(-2,3525)
coef=[witness(*(int(i==j) for i in range(4))) for j in range(4)]
assert val+sum(map(abs,coef))*F(1,100000)<0
print("synthetic readings pass slope checks but 1-u moment determinant is -1/1875")
print("nonnegative polynomial integral -2/3525, remains negative at simultaneous 1e-5 bands")
for name,l,ratio in [
    ("glass",F(314,1000),F(8,5)),("WPS",F(79,100),F(3,2)),
    ("2325",F(93,100),F(115,100)),("2500",F(94,100),F(1107,1000))]:
    K=1/ratio
    assert l*l<K<=1
    print(f"nominal 40 C {name}: lambda^2={float(l*l):.6f}, K/K0={float(K):.6f}")
print("printed endpoints within basic bounds; no uncertainty or affine-mechanism conclusion")
