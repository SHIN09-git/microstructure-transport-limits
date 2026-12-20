from fractions import Fraction as F
a,b=F(5,4),F(7,4)
q=F(35,16)
assert a+b==3 and a*b==q and 1<a<b<3
x=F(9,8)
assert 1<x<a and 1/(1-x)<0 and (x*x-3*x+q)/(3-x)>0
assert 1+2==3 and 1*2==2
assert max(x*(3-x) for x in [F(k,100) for k in range(101)])==2
assert F(3,2)*(3-F(3,2))==F(9,4)
print("normal-limited cutoff 2 versus tangent-only cutoff 9/4")
print("q=35/16, x=9/8: real tangent roots but wrong surface spectral sign")
