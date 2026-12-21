"""Exact rational brackets for complementary transmission exponents."""
from fractions import Fraction as F
def arc(x,n):
    a=sum((-1)**j*x**(2*j+1)/F(2*j+1) for j in range(n))
    b=a+(-1)**n*x**(2*n+1)/F(2*n+1)
    return min(a,b),max(a,b)
u,v=arc(F(1,5),16);p,q=arc(F(1,239),7)
pl,ph=16*u-4*q,16*v-4*p
a,b=arc(F(1,2),36)
lo,hi=4*a/ph,4*b/pl
assert F(59,100)<lo<hi<F(60,100)
assert F(140,100)<2-hi<2-lo<F(141,100)
print("contrast 4: active exponents (0.59,0.60); complementary exponents (1.40,1.41)")
print("the leading complementary angular exponents sum to 2 exactly")
