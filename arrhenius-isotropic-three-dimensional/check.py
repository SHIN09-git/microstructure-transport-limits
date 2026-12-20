from fractions import Fraction as F
p,a,b,K,d=F(4,100),F(26,100),F(7,1000),F(19,100),3
r=b/a;h=1-r;f=K/a;m1=1-p;m2=m1-p*(1-p)/d
M=f/r;N=1-h*m1;B=1-2*h*m1+h*h*m2
aa=N/B;bb=1/B;cc=M/B;l=F(1);u=1/r
v=bb-aa*aa;jj=-bb+(l+u)*aa-l*u
assert v>0 and jj>0
k1=(aa*bb-cc)/v;k0=-bb-k1*aa
f4lo=-2*k1*cc-(k1*k1+2*k0)*bb-2*k1*k0*aa-k0*k0
t=(-cc+(l+u)*bb-l*u*aa)/jj
assert l<t<u
f4hi=(u+l+2*t)*cc-(l*u+2*t*(l+u)+t*t)*bb+(2*t*l*u+t*t*(l+u))*aa-t*t*l*u
theta0=r/f*(M-r*B*f4hi)/h
theta1=r/f*(M-r*B*f4lo)/h
qb=(a-K)/(a-b)
assert b*qb*qb/(K*p)<theta0<theta1<1-a*(1-qb)**2/(K*(1-p))
assert F(17588,100000)<theta0<F(17590,100000)
assert F(25060,100000)<theta1<F(25063,100000)
def hs(p):
 return b+(1-p)/(1/(a-b)+p/(d*b))
assert hs(F(1,100))>K>hs(1-F(99,100)**3)
print("isotropy-tightened theta interval:",float(theta0),float(theta1))
print("PASS")
