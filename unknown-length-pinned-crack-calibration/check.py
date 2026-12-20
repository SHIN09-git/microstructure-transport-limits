from fractions import Fraction as F

checks=0
for g in map(F,[1,2,3]):
 for gp in map(F,[-3,-1,1,2]):
  for gpp in map(F,[-2,0,4]):
   for lam in (F(1,3),F(1),F(3)):
    for sq in (F(1,2),F(1),F(3)):
     q=sq**2; a=sq/lam
     b=-g*gp/2;k=2*g**2/lam**2+gp**2/2-g*gpp
     qp=(2-k*q)/b;d=sq*gp/g
     dp=qp*gp/(2*sq*g)+sq*(gpp/g-(gp/g)**2)
     assert dp==(2*a-(2/g**2+d**2/2)/a)/lam
     checks+=1
print('Riccati elimination, exact rational checks:',checks)
checks=0
for ratio in (F(1,3),F(1,2),F(2),F(3)):
 for j in range(1,10):
  for q in (F(j,9),F(j),F(9*j)):
   k=ratio**2; h=F(7,11)
   assert (1+q+h)/(1+k*(q+h))-(1+q)/(1+k*q)==h*(1-k)/((1+k*q)*(1+k*(q+h)))
   checks+=1
print('Second-scan multiplier monotonicity, exact checks:',checks)
print('PASS')
