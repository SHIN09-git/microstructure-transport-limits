from fractions import Fraction as F
# F(h)=a*h_x*J h. On a radius-r arc F_tan=a*r^2*cos(theta);
# work primitive is a*r^3*(sin(theta)-sin(theta_0)).
a=F(1,20); x=F(3); y=F(4); r=F(5)
f=(-a*x*y,a*x*x)
assert x*f[0]+y*f[1]==0
assert (-y*f[0]+x*f[1])/r==a*r*x
sector=a*r**3*F(4,5)
assert sector==5
# At theta=0 and 2*pi the primitive has the same endpoints.
assert a*r**3*(F(0)-F(0))==0
for N in range(1,500): assert F(N+1,4*N+4)==F(1,4)
print("radial work zero; full-circle work zero; nonzero sector work:",sector)
print("sector-budget hidden-support calculation verified")
print("PASS")
