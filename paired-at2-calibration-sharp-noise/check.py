from fractions import Fraction as Q
n=0
for lam in (Q(1,3),Q(1),Q(3)):
 for a in map(Q,range(1,8)):
  for E in map(Q,range(1,8)):
   for d in map(Q,[-3,-2,-1,1,2,3]):
    p=lam*a
    S=2*E*E+d*d/2
    gp=-d/p;dp=2*p/(lam*lam)-S/p
    assert -gp*dp/(2*d)+S*gp*gp/(2*d*d)==1/(lam*lam)
    n+=1
print('Exact weak-calibration identities:', n)
for N in range(3,40):
 e=Q(1,N)
 t=(1+e,1-e,1+e/2,1-e/2)
 H=sum(1/u for u in t)/len(t)
 assert sum(t)/len(t)==1
 assert sum(1/(H*u) for u in t)/len(t)==1
 assert H-1==sum((u-1)**2/u for u in t)/len(t)>0
print('Matching of both cellwise means: PASS')
for beta in (Q(1,7),Q(1,3),Q(1,2),Q(2,3),Q(1)):
 assert 1+(beta-1)/(beta+1)==2*beta/(1+beta)
 assert beta/(1+beta)+beta/(1+beta)==2*beta/(1+beta)
print('Sharp noise exponent balance: PASS')
