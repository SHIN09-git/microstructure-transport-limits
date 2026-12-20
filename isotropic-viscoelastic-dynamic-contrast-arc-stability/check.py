from fractions import Fraction as F
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    den=b[0]**2+b[1]**2
    re,im=mul(a,(b[0],-b[1]))
    return F(re,den),F(im,den)
z=(F(3,2),F(1,2))
a=div((1-z[0],-z[1]),(1+z[0],z[1]))
assert a==(-F(3,13),-F(2,13))
assert mul(a,a)==(F(5,169),F(12,169))
assert a[0]*a[0]+a[1]*a[1]==F(1,13)<1
print("exact complex dynamic contrast and mapped x verified")
