from fractions import Fraction as F
def S(s,p,J=64):
    lo=sum(abs(j+s)**-p for j in range(-J,J+1))
    return lo,lo+F(2,p-1)*F(2*J-1,2)**(1-p)
def bounds(s):
    a,b=S(s,2);c,d=S(s,3)
    return c/b,d/a
s,t=F(1,8),F(1,4)
l,u=bounds(s);m,n=bounds(t)
assert F(763,100)<l<u<F(765,100)
assert F(341,100)<m<n<F(342,100)
assert l-n>F(421,100)
print("certified J intervals (7.63,7.65) and (3.41,3.42); gap >4.21")
c,h=F(1,7),F(1,1000)
J,K=(l+u)/2,(m+n)/2
V,W=c+h*J,c+h*K
assert (J*W-K*V)/(J-K)==c
assert (V-W)/(J-K)==h
print("PASS")
