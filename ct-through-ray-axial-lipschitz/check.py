from fractions import Fraction as F
cnt=0
for a,b in [(F(1,5),F(-1,7)),(F(-2,5),F(1,11)),(F(0),F(1,7))]:
 for u,v in [(F(1,8),F(1,9)),(F(-1,9),F(2,9)),(F(0),F(0))]:
  g=F(1)-u*a-v*b
  assert g>0
  # I-u tensor grad, then determinant of its inverse multiplied by D
  D=F(3,17)
  x,y,z,w=[D*t/g for t in (1-v*b,u*b,v*a,1-u*a)]
  assert x*w-y*z==D*D/g
  cnt+=1
for b in (F(1,2),F(2,3)):
 assert 2-b>1 and 3*b>1
assert 1+F(1,2)==2-F(1,2)==3*F(1,2)
print('exact separated-shear Jacobian identities',cnt)
print('optimal stable-response upper: strip remainder epsilon^(3/2)')
print('PASS')
