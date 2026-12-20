from fractions import Fraction as F
t,d,g=F(3,2),F(3),F(4)
A0=3*t*d*g/(d+g); A1=t*(1+3*(g-d)/(d+g)); A2=3*t/(d+g)
assert (8*t+A1)**2==9*A1*A1+32*A0*A2
s=3*t/A2; r=(A1/t-1)/3
assert (s*(1-r)/2,s*(1+r)/2)==(d,g)
print('leading normalized thickness and both moduli invert exactly')
a,B=F(9),F(2)
def obs(h,k,d,g):
    s=k*(1+h); u=1-(1+h)**-3
    A=d*(g-s)/(d+g); J=(s-g)/(d+g)
    return B*(s+u*A)/(a+s+u*(A+a*J))
for h in (F(1,100),F(1,1000),F(1,10000)):
    for k in (F(0),F(1,100),F(1),F(100),h**-2,F(10000000)):
        diff=abs(obs(h,k,F(3),F(4))-obs(h,k,F(4),F(4)))
        assert diff<=h
    assert obs(h,F(0),F(4),F(4))-obs(h,F(0),F(3),F(4))>h/10
print('18 rational comparisons, including k=10^7 or h^-2: change <= h; at k=0 change > h/10')
