from fractions import Fraction as F

for a,b in [(F(1,101),F(2,101)),(F(1,10**9),F(1,10**6)),(F(1,5),F(2,7))]:
 u=b/(a+b); rem=1-a-b
 avg=b+rem*u
 assert avg==u
 dirichlet=a*b+a*rem*u*u+b*rem*(1-u)**2
 assert dirichlet==a*b/(a+b)
 assert dirichlet/a==u
print("constant spherical kernel: exact cap/area = a*b/(a+b), transmission = b/(a+b)")
eps=F(1,10**8)
root=F(1,10**4)
assert root*root==eps
s0=10*root
assert s0 < F(1,4)
turntime=8*eps/(8*root)
assert turntime==root<s0
assert 4*eps-8*eps+turntime**2==-3*eps
print("offset crossing Taylor check: depth <= -3*epsilon at the test time")
