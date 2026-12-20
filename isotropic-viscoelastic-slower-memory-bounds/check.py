from fractions import Fraction as F
d=F(2); f=F(1,2); a=F(1); b=F(3)
delta=b-a; m1=f*(1-f)/d
lo=(1-f)/d; hi=1-f/d
G=lambda t:delta**2*t/((b-delta*t)*(b+1-delta*t))
A,B,D=delta**2,delta*(2*a+1),a*(a+1)
y=d/f
assert D*((A+B)*y*y+2*A*y)>=A*A
assert (f*G(lo),m1*G(hi)/hi)==(F(2,35),F(2,15))
assert (m1/hi)*hi/(1-hi)==1-f
# A contrast where initial convexity occurs but the tangent condition still passes.
A,B=F(25),F(15)
assert A*A>3*A*D+B*D and D*((A+B)*y*y+2*A*y)>=A*A
print("sharp isotropic bounds: 2/35 to 2/15")
print("global tangent criterion also admits an initially convex case")
