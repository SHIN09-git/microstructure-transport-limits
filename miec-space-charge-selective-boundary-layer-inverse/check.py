from fractions import Fraction as F
sig,c,L,R=F(2),F(8),F(3),F(4)
factor=sig/(c*L**2)
A=lambda h:factor*(1/R-1/(R+h))
h1,h2=F(1),F(3)
b=(h2/A(h2)-h1/A(h1))/(h2-h1)
a=h1/A(h1)-b*h1
assert a/b==R
assert b/(L**2*R)==c/sig
assert A(h1)>0 and A(h2)>A(h1)
print("two exact high-frequency differences recover R=4 and c/sigma=4")
