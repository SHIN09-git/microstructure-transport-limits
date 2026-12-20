from fractions import Fraction as F
b=F(1,128)
u={1:1/(1+b),49:b/(1+b)}
v={}
for a,x in u.items():
 for c,y in u.items():v[a+c]=v.get(a+c,0)+x*y
assert v=={2:1/(1+b)**2,50:2*b/(1+b)**2,98:b*b/(1+b)**2}
assert list(v)==[2*n*n for n in (1,5,7)]
assert 49*b<1 and 50*b+49*b*b<1
assert 1+48*b/(1+b)==1+F(48,129)>F(137,100)
for j in range(1,12):
 for k in range(1,12):
  assert (F(j*j,k*k)==F(j*(j+1),k*(k+1)))==(j==k)
print("exact absorbing-mode resonance, nonnegative loadings and distinct finite-Robin gap endpoints")
print("PASS")
