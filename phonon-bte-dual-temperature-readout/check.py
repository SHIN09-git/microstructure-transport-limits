from fractions import Fraction as F
a=[F(1),F(3)]; v2=[F(1),F(4)]; p=[F(1,3),F(2,3)]; s=F(2)
mp=sum(w/(s+k) for w,k in zip(p,a))
d=sum(w*t/(s+k)**2 for w,t,k in zip(p,v2,a))
level_shift=-d/(2*mp)
inverse_slope=d/mp+level_shift
assert inverse_slope==d/(2*mp)>0
j=sum(w/k for w,k in zip(p,a))
u_s=sum(w/(k*(s+k)) for w,k in zip(p,a))/j
assert s*u_s==1-mp/j
print('exact level curvature and energy-identity coefficient checks: PASS')
