from fractions import Fraction as F
beta=F(1,4); h0=F(1); h1=1+beta
dL=h0*h0-beta*h0; dR=h1*h1+beta*h1
assert (dL,dR)==(F(3,4),F(15,8))
Knew=1/h1+1/dL+1/dR
assert Knew==F(8,3)
assert 3*F(1,4)*F(3,4)==F(9,16)==Knew*(1-F(5,32))/4
assert F(1,100)*(1+beta/2)==F(9,800)
assert 1/h1==F(4,5) and 1/(h1*h1)==F(16,25)
print("exact harmonic gauge contacts, baseline product and right-end factors")
