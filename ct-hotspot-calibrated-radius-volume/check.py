from fractions import Fraction as F
# Coefficient for gamma=1/2: angular-energy factor gamma^2
# divided by radial integration factor 2*gamma and flux factor 2*gamma.
g=F(1,2)
assert g*g/(2*g)/(2*g)==F(1,4)
for h in (F(1,50),F(1,117),F(3,125)):
 P=4*h
 for delta_over_pi in (-12*h*h,0,11*h*h):
  rp=(P+delta_over_pi/P)/2
  rm=(P-delta_over_pi/P)/2
  assert min(rp,rm)>0 and rp+rm==P
  assert rp*rp-rm*rm==delta_over_pi
# arithmetic in Q(sqrt(2))
def mul(t,u): return (t[0]*u[0]+2*t[1]*u[1],t[0]*u[1]+t[1]*u[0])
K=(3,2)
Km1=(2,2)
assert mul((-1,1),Km1)==(2,0)
assert mul((2,2),Km1)==(4*K[0],4*K[1])
print("PASS exact dual-radius endpoints and nine area/perimeter compensators")
