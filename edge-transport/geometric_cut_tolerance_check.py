from fractions import Fraction as F
from math import factorial
g=F(9,2000);s=(1-g)/2;b=F(1,10);r=F(1,8000000);z=F(1,40);B=F(103,1000)
m=F(4,5);nu=F(7,4);eta=F(1,10**6)
assert 0<r<r+g/4<z<b<B and 2*(b-r)/nu<2*s
for i in range(101):
    d=F(i,100)*g/4
    assert r <= r+min(r,d)/5 <= r+m*d <= r+d
    assert d!=0 or r+min(r,d)/5==r+m*d==r
q=8*b*r-4*r*r
D=(b-r)*g*g-g**3/12
assert ((2*s)**3+3*g*q+3*D-F(1,2))/8 < (s-B)**3
T8=48*D
assert T8==F(193670757,2000000000000)<F(1,10000)
lo_area=1-4*s*s-4*b*g
assert lo_area==F(28719,4000000)
L0,L1,L2= map(F,("8.883","12.207","13.593"))
for upper,target in ((L0,1+m*g/(4*r)),(L1,z/r),(L2,b/r)):
    assert sum(upper**i/factorial(i) for i in range(65))>target
G=(1/m+m/3)/b*L0
C=(1/nu+nu/3)/(2*b)
R1=G+C*L1+1/(4*b*z)
R2=2*b/(b-z)*(G+C*L2+1/(4*b*b))
w=F(6,5)*r
qup=8*b*w-4*w*w
B0=(qup+(1-qup)*eta)/g
base_ratio=(1/R1+2/R2)/B0
assert base_ratio>F(2581,100)
m0=F(21,200); W=F(1,2)-m0; a0=g/2; k=(W-a0)/W
dB3=((2*s)**3+3*g*q-F(1,2))/8
assert dB3>(s-m0)**3 and m0>b
log=F(646,125)
assert sum(log**i/factorial(i) for i in range(55))>W/a0
beta=(1-4*W*W)/(2*a0)+4*(1+k*k/3)*((W/k+a0/(k*k))*log-W/k)
assert beta<F(46201,500)
Bup=eta*beta+(1-eta)*qup/g
ratio=(1/R1+2/R2)/Bup
assert ratio>F(1349,25)
nominalB=eta*beta+(1-eta)*q/g
nominal=(1/F(4903823,16800)+2/F(755653,1260))/nominalB
assert nominal>F(2949,50)
print("continuum cut areas in each phase and axis:",q,lo_area)
print("maximal structured edit distance D8 <=",T8)
print("gap-only baseline lower %.12f"%float(base_ratio))
print("corner-shielded unweighted energy upper %.12f"%float(beta))
print("exact improved all-direction ratio lower",ratio)
print("decimal improved certified lower %.12f"%float(ratio))
print("unperturbed cubic pair same corner-shielded bound %.12f"%float(nominal))
