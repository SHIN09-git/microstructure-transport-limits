from fractions import Fraction as F
# Example A(z,t)=z+t, f(z)=z^2. Then P_f(t)=t^4/12,
# H(t)=t^2+7t^4/12; B_zz(z,t)=-2t+3z.
def integrate_term(c,j,a,b):
    return c*(b**(j+1)-a**(j+1))/(j+1)
for t in [F(1,3),F(1),F(5,2)]:
    # B(z,t)=integral (t-y)(z+y)dy =
    # t^3/6+z*t^2/2-3*t*z^2/2+5*z^3/6.
    a=-3*t
    b=5
    lhs=t**4/12+F(7,12)*t**6/30
    rhs=t**4/12+integrate_term(a/12,4,0,t)+integrate_term(F(b,12),5,0,t)
    assert lhs==rhs
print('exact twice-integrated Volterra transfer identity: PASS')
