from fractions import Fraction as F
A=F(2); cap=F(3,5)
for N in (8,32,128):
    d=F(1,20); h=F(1,N)
    C=lambda alpha: cap+alpha-h*h/(A+alpha)
    sym=(C(d)+C(-d))/2-C(0)
    assert sym==-h*h*d*d/(A*(A*A-d*d))
    assert abs(sym)<h*h*d*d
    print(N,"exact affine cancellation and quadratic drift residual")
old=(F(1,4),F(1,7),F(1,11))
new=(F(1,3),F(1,8),F(1,12))
contact=(F(2,3),F(1,2),F(3,5))
fit=tuple(c+a-b for a,b,c in zip(old,new,contact))
assert all(F(1,4)<x<1 for x in fit)
assert tuple(c+a for a,c in zip(old,contact))==tuple(c+b for b,c in zip(new,fit))
print("PASS")
