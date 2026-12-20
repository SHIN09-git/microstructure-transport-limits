from fractions import Fraction as Q
for i in range(1,50):
 t=Q(i,100);c=(1-t*t)/(1+t*t);q=2*t/(1+t*t)
 assert 0<c<=1 and 1-c<=q*q
 for x,y in [(Q(1),Q(0)),(Q(0),Q(1)),(Q(17,79),Q(92,37))]:
  assert c*(x+y)<=c*x+y/c<=(x+y)/c
print("Rational normal-rescaling comparison: PASS")
v=[Q(1),Q(2),Q(3),Q(4),Q(2)]
mean=sum(v)/len(v)
def avg(start,k):
 return sum(v[(start+i)%len(v)] for i in range(k))/k
for k in (5,10,15,20):
 assert all(avg(p,k)==mean for p in range(5))
for k in (4,6,9,11,14,16):
 assert min(avg(p,k) for p in range(5))<mean<max(avg(p,k) for p in range(5))
print("Blind and nonblind strip-width witnesses: PASS")
