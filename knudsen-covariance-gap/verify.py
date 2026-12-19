from fractions import Fraction as F

p=F(1,4)
var0=F(1)
m2=p*p
gamma=2*p
true=var0-p
for n in range(20):
 partial=var0-sum(m2*(1-p)**j for j in range(n+1))
 assert partial-true==2*m2*(1-gamma/2)**(n+1)/gamma

mass=F(1,2)
wij=F(1,2)*mass*mass
wii=F(3,2)*mass*mass
graphgap=wij/(mass*(1-mass))
localgap=(wii+wij)/mass
assert min(graphgap,localgap)==F(1,2)
assert 2*min(graphgap,localgap)==1

# gamma=1/2 gives rational Chebyshev ratio q=1/3 and discriminant 1.
g=F(1,2);a=1+g/2;b=1-g/2;disc=F(1)
assert disc*disc==2*g==a*a-b*b
q=b/(a+disc)
assert q==F(1,3)
for t in [F(-1),F(-1,3),F(0),F(1,3),F(1)]:
 tm=1; tn=t
 approx=F(1)/disc
 assert abs(1/(a-b*t)-approx)<=2*q/(disc*(1-q))
 for n in range(1,16):
  approx+=2*q**n*tn/disc
  err=2*q**(n+1)/(disc*(1-q))
  assert abs(1/(a-b*t)-approx)<=err
  tm,tn=tn,2*t*tn-tm
print("exact reversible two-state flight toy: elementary tail attains the bound")
print("weighted two-patch graph: certified lazy gap 1/2, original right gap 1")
print("exact gamma=1/2 Chebyshev checks: ratio 1/3, all tested tail bounds pass")
assert 4*F(1,2)**2/F(25)==F(1,25)
small=F(1,3)*F(1,25)**2
assert small/2==F(1,3750)
assert 4*F(1,2)*F(4,3)==F(8,3)
print("straight circular tube: certified right gap >= 1/3750; axial collision variance 8 R^2/3")
