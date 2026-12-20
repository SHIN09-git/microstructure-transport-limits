from fractions import Fraction as Q
for lam in (Q(1,3),Q(1),Q(7,3)):
 for raw in (Q(1,10),Q(1),Q(5,2)):
  for perturb in (Q(1,17),Q(1,5)):
   k0=1/(2*lam**2)
   K0=raw
   K1=raw*(1+perturb**2)
   k1=k0*K0/K1
   assert k1*K1==k0*K0
   assert Q(1,2)/k1-lam**2==lam**2*perturb**2
print("Exact equality of the right/left logarithmic flux exponents: PASS")
for d in (Q(1,2),Q(1),Q(5,3)):
 for eps in (Q(-1,5),Q(1,5)):
  for c in (Q(-1),Q(0),Q(2,3),Q(1)):
   r=eps*c
   assert 1/(d+r) == 1/d-r/d**2+r*r/d**3-r**3/(d**3*(d+r))
for beta in (Q(1,7),Q(1,3),Q(1,2),Q(1)):
 assert 1+(beta-1)/(beta+1)==2*beta/(beta+1)
 assert beta/(beta+1)*(beta+1)==beta
print("Reciprocal Taylor identity and rates: PASS")
