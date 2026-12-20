from fractions import Fraction as Q
n=0
for a in (Q(3,4),Q(1),Q(2)):
 for u in (Q(1,5),Q(1),Q(6)):
  for lam in (Q(1,2),Q(1),Q(3,2)):
   for sign in (-1,1):
    for z in (Q(1),Q(3,2),Q(2)):
     for eps in (Q(-1,4),Q(0),Q(1,4)):
      ap=eps*2*a*a/(lam*z)
      up=sign*z*u/(lam*a)
      upp=u/(lam*lam)-ap*up/a
      vp=2*u*up+2*lam*lam*up*upp
      assert vp==2*u*up*(2-lam*lam*ap*up/(a*u)) and sign*vp>0
      n+=1
print('Strict oriented kernel slopes:',n)
for p in range(1,12):
 for q in range(2,12):
  for h in (Q(1,3),Q(3,2)):
   for k in (Q(1,3),Q(1,2)):
    assert p*(q-k)-(p+h)*q<0
print('Arc basis determinant: PASS')
for beta in (Q(1,7),Q(1,3),Q(1,2),Q(2,3),Q(1)):
 assert (1+beta)*(2*beta/(1+beta))==2*beta
print('Finite upper-grid exponent: PASS')
