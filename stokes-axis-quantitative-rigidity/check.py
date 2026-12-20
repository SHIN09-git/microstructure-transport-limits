from fractions import Fraction as Q
eta = Q(1,3)
assert 1-2*eta==eta
assert (1-eta)/2==eta
assert Q(1,2)>eta
# x+y=1, x/y=81/16 gives one exact nontrivial ellipse check when p*q=1.
p,q=Q(3,2),Q(2,3)
assert p*q==1
c=2/(p*p+q*q)
assert c==Q(72,97)
assert 1-c==Q(25,97)
print('chosen η=d^(1/3): shape, transfer and perimeter contributions balanced')
print('ellipse r factors 3/2 and 2/3: K/K_cylinder = 72/97')
print('PASS arithmetic; not a numerical PDE or independent proof review')
