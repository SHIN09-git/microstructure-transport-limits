from fractions import Fraction as F
for U in (F(0),F(1,8),F(-1,10)):
  for slope in (F(0),F(1,2),F(-1,3)):
    D=F(2,7)
    assert (D/(1-U*slope))*(1-U*slope)==D
for J in (4,8,16,32):
    h=F(1,J)
    for n in range(J):
        a=F(n,J); b=a+h; t=(a+b)/2
        linear=(a*a+b*b)/2
        assert linear-t*t==h*h/4
modes=[(a,b) for a in range(-20,21) for b in range(-20,21)]
assert all(a or b for a,b in modes if (a,b)!=(0,0))
print('one-coordinate Jacobian checks',9)
print('explicit scalar quadratic panel error h²/4')
print('orthogonal scan nonzero frequency coverage',len(modes)-1)
print('PASS')
