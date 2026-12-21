from fractions import Fraction as F
n=0
for s in (F(101,100),F(3,2),F(2),F(7,3)):
 for a in (F(1),F(-3,5)):
  for b in (F(0),F(-1),-a*s**2,-a*s**4,F(13,7)):
   for c in (F(0),F(9,2)):
    y=[c+a*s**j+b*s**(-j) for j in range(5)]
    d=[y[i+1]-y[i] for i in range(4)]
    j=max((1,2), key=lambda k:abs(d[k]))
    assert abs(d[j])>=abs(a*(s-1))*s*s*(s-1/s)/(s+1)
    assert (d[j-1]+d[j+1])/d[j] == s+1/s
    n+=1
 for d0 in (F(1),F(-3,5)):
  a=d0/((s-1)*(1-s*s)); b=a*s**3; c=1-a-b
  y=[c+a*s**j+b*s**(-j) for j in range(4)]
  assert y==[1,1+d0,1+d0,1]
for a,b in [(F(2),F(-3,7)),(F(0),F(1)),(F(-1,3),F(0))]:
 r,R=F(1,3),F(2,3)
 P=lambda t:a*t+b/t
 assert (R*P(R)-r*P(r))/(R*R-r*r)==a
print(f"PASS gauge-free five-ray estimator, {n} exact signed cases")
print("PASS four-ray alias family; PASS two-ring cancellation")
