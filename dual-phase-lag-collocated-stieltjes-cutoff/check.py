from fractions import Fraction as F
b=F(3,4)
def Q(r,a,b): return r*r-(1+a*b)*r+a
def D(a,b): return (1+a*b)**2-4*a
lo,hi=F(4,9),F(4)
assert D(lo,b)==D(hi,b)==0
assert (1+lo*b)/2==F(2,3)<1
assert (1+hi*b)/2==2>1/b>1
assert Q(1,lo,b)>0 and Q(1/b,lo,b)>0
assert D(F(1),b)<0
assert D(F(8),b)>0 and (1+8*b)/2>1/b and Q(1/b,8,b)>0
assert Q(1,F(3),F(5,4))<0 and Q(F(4,5),F(3),F(5,4))<0
assert (1-F(3,2))<0 and 1/b<F(3,2)<2
print("beta=3/4: lower threshold 4/9; upper real threshold 4; intervening complex")
print("upper real endpoint: strictly negative density at x=3/2")
print("beta>1: 1 and 1/beta between quadratic rates")
