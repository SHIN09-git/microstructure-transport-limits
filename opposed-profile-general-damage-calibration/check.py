from fractions import Fraction as Q
n=0
for exponent in range(1,7):
 for a in (Q(1,3),Q(2),Q(11,7)):
  for lam in (Q(1,5),Q(3,2)):
   for L,R in ((Q(1,4),Q(1,5)),(Q(1,2),Q(2,3)),(Q(1),Q(1))):
    for zl,zr in ((Q(1),Q(-1)),(Q(3,5),Q(-7,9))):
     k=Q(1,2)/lam**2
     zlp=a*exponent*L**(exponent-1)/(2*lam)
     zrp=a*exponent*R**(exponent-1)/(2*lam)
     D=(zl-zr)/(lam*a); F=zl/(zl-zr)
     dF=(zlp*(zl-zr)-zl*(zlp-zrp))/(zl-zr)**2
     assert dF==k*((1-F)*exponent*L**(exponent-1)+F*exponent*R**(exponent-1))/D
     assert (zlp-zrp)/lam==k*a*exponent*(L**(exponent-1)-R**(exponent-1))
     n+=1
print("Exact interior flux-ratio identities:",n)
for eps in (Q(1,17),Q(1,7),Q(1,5)):
 t=(1+eps,1-eps)
 H=sum(1/v for v in t)/2
 assert sum(t)/2==sum(1/(H*v) for v in t)/2==1
 assert H-1==sum((v-1)**2/v for v in t)/2
for beta in (Q(2,17),Q(1,3),Q(1,2),Q(1)):
 assert 1+(beta-1)/(1+beta)==2*beta/(1+beta)
print("Matched time means and exponents: PASS")
