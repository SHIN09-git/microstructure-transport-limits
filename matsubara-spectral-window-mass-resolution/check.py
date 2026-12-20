from fractions import Fraction as F
# A pair of atoms across zero has unit threshold ambiguity but tiny complex response difference.
h=F(1,1000)
for w in map(F,(1,3,5,101)):
    diff=2*h/(w*w+h*h)
    assert 0<diff<=2*h
print('two atoms across the threshold: unit mass ambiguity and uniform Cauchy separation <= 2h')
for N in (3,6,12):
    d,k=3,8
    assert k*N-d*(N-1)>3*N
print('shifted sine packets retain frequencies above the degree-3N cancellation space')
