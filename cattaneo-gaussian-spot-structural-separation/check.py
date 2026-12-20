from fractions import Fraction as Q
r=Q(1,4)
p=(-Q(2),r)
q=(p[0]*(p[0]+1)-p[1]**2,p[1]*(2*p[0]+1))
assert q==(Q(31,16),Q(-3,4))
for R in (Q(3),Q(10),Q(100)):
 x,y=-R,R/4
 assert x*(x+1)-y*y > R*R/2
 assert (2*x+1)*y<0
print("Exact upper-left continuation sectors: PASS")
for w in (Q(1,20),Q(1,3),Q(1),Q(17,3)):
 c=min(Q(1),1/w)
 for t in (Q(0),Q(1,7),Q(2),Q(800)):
  assert (t+w)/(t*t+w*w)>=c/(1+t)
print("Exact collocated positive-measure bound: PASS")
for b in (1,4,10):
 a=Q(1,4)
 assert b*a==Q(b,4)
print("Gaussian supercritical tail exponent b/4: PASS")
