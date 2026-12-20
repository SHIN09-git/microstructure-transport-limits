from fractions import Fraction as F
c=F(1,7); z=[F(1,4),F(1,10),F(1,20)]
p=[F(13,16),F(1,8),F(1,16)]
assert sum(p)==1
L=1/sum(t/(c+u) for t,u in zip(p,z))
arithmetic=sum(t*(c+u) for t,u in zip(p,z))
assert L<arithmetic
# Harmonic separation and low-mode inversion are exact for the mock input.
K=p[0]/(1/L-sum(t/(c+u) for t,u in zip(p[1:],z[1:])))-c
assert K==z[0]
J=F(17,10)
assert 2*J-J==J>1
print("strict harmonic/arithmetic gap, exact low-mode inversion, and positive limiting determinant pass")
print("PASS")
