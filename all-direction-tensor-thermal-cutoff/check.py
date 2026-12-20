from fractions import Fraction as F
x=F(2,3)
a=1/(1-x); b=F(3)
h=(a+b)/2
hp=1/(2*(1-x)**2)
assert a==b and h==x*hp and x/h==F(2,9)
assert F(2,9)<F(1,4)<F(1,3)
# x/3 increases to x=2/3; then x(1-x) is decreasing.
assert x/3==x*(1-x) and 1-2*x<0
print("axis cutoffs 1/4 and 1/3; strict oblique all-direction cutoff 2/9")
