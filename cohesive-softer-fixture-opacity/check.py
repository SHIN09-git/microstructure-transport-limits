from fractions import Fraction as F
M=F(7,3)
for m in [M,F(2),F(1,100)]:
    for j in range(1,101):
        t=F(j,101)
        for a in [F(1,8),F(1,4)]:
            C=lambda b: M*(4*b+a*(b-1)**2*(2-b)**2)-(M-m)*b*b/2
            computed=C(1+t)-(1-t)*C(1)-t*C(2)
            formula=M*a*t*t*(1-t)**2+(M-m)*t*(1-t)/2
            assert computed==formula>0
print("interior gaps positive in both laws, including equal and softer fixtures")
print("PASS")
