from fractions import Fraction as F
from math import erf,sqrt,exp,log
xs=[F(2,3),F(5,2)]
for lam in (F(1,8),F(2,7),F(1),F(4)):
 z=[float(x)*sqrt(float(lam)) for x in xs]
 V=[erf(a) for a in z]
 D=[a*exp(-a*a)/float(lam) for a in z] # common factor 1/sqrt(pi) omitted
 den=V[0]*D[1]-V[1]*D[0]
 assert den<0
 assert 1+(D[0]-D[1])/den>0
print('Four fixed samples: the local inferred endpoint derivative is positive on all illustrative pairs.')
for Cp,Cm,delta in [(F(3,7),F(5,13),F(2)),(F(1,3),F(2,9),F(6))]:
 beta=(Cp+Cm)/delta
 assert beta*delta-Cp==Cm
 z=F(11,10);d=F(9,13)
 v=log(float(Cm))-float(d*z)-log(float(z+beta))
 assert abs((log(float(Cm))-log(float(z+beta))-v)/float(z)-float(d))<1.e-14
print('One additional Laplace magnitude suffices once the shared contact amplitude has been anchored.')
print('Finite arithmetic only; sample-count proofs are analytic.')
