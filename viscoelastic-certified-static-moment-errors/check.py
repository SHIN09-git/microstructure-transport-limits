from fractions import Fraction as F
R=F(3); sig=F(2); eps=F(1,7)
for l in (F(1,5),F(1),F(10)):
    r=R/(1+l)
    assert (r-sig)/(r+sig)==(R-sig*(1+l))/(R+sig*(1+l))
    exact=1/(l*(1+l))
    reg=(1/(l+eps)-1/(1+l))/(1-eps)
    assert reg==exact*l/(l+eps)<exact
# In the extreme eigenvalue Z=1, additive unit residuals exactly attain the quadratic bound.
e0,e1=0,0
for n in range(2,12):
    e0,e1=e1,2*e1-e0+1
    assert e1==n*(n-1)//2
print("shifted contraction, semidefinite lost-mass identity and quadratic residual bound verified")
