from fractions import Fraction as Q
for N in (3,11,31,101):
 G=Q(16); C=Q(1,1000); L=Q(1,10)
 ell=G/N**2; h=C/(N**2*G); R=N*h
 assert ell/h==G**2/C
 m=(1/R**2)//340
 q=m*h*h/G
 eta=L*h*h/G**2
 assert eta*m*N**2*ell/q==L
 assert 1/eta==G**2/(L*h*h)
 assert h/q==C/(m*R*R)
 assert q/(m*h)==h/G
upper=8*Q(6,5)**2+1
lower=132-1
assert lower/upper==Q(3275,313)>10
print('exact normalization: eta=lambda*h^2/G^2; m h^2/G and m N^2 ell')
print('exact limiting protected margin:',lower/upper)
print('proof estimates are analytic and no finite threshold is certified')
