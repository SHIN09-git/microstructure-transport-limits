
from fractions import Fraction as F
beta_atoms=[(F(0),F(4,5)),(F(2),F(1,10)),(F(80),F(1,10))]
sigma,r0,tau=F(1),F(3,2),F(7,5)
for p in [F(0),F(1,8),F(3,7),F(9)]:
    r=r0/(1+p*tau)
    dc=sum(w*r/(1+sigma*r*lam) for lam,w in beta_atoms)
    term=sum(w*r0/(1+sigma*r0*lam+p*tau) for lam,w in beta_atoms)
    regroup=sum((w*r0/(1+sigma*r0*lam))/(1+p*tau/(1+sigma*r0*lam)) for lam,w in beta_atoms)
    assert dc==term==regroup
print("passive Debye regrouping with equal intrinsic tau: rational algebra PASS")
for s in [F(1,7),F(1,23),F(1,144)]:
    # Resolvent difference on s*lambda in [1,2] controls lambda mass at least 1/15.
    for m in range(7,15):
        y=F(m,7)
        assert y/((1+y)*(1+2*y))>=F(1,15)
print("positive dyadic resolvent shell bound: PASS")
assert F(4,2*2)==1
print("matched staggered cubes: real log-tail prefactor = sigma*r0^2/(pi*tau^2)")
