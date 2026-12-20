from fractions import Fraction as F
for d in (2,3):
 for p in (F(1,5),F(1,2),F(4,5)):
  L=1+d*(1-p)/p;U=(d-1)*(1-p)/(d-1+p);B0=p*(d-1+p)/d
  m1=p/B0;m2=1/B0;var=m2-m1*m1
  assert B0*var==U
  t=(m2-m1)/(m1-1)
  assert t==d/p and B0*((1+2*t)*m2-(2*t+t*t)*m1+t*t)==L
  r=F(1,10**12);k=F(1,10**6)
  def mix(m,c,q):
   return m*(c+(d-1)*m+(d-1)*q*(c-m))/(c+(d-1)*m-q*(c-m))
  A=mix(r,1,1-p);B=mix(1,r,p)
  def at(m,c):
   q=(k-m)*(c+(d-1)*m)/((c-m)*(k+(d-1)*m))
   assert 0<q<1 and mix(m,c,q)==k
   s=c/m
   N=s*(1+(d-1)*q)+(d-1)*(1-q);D=s*(1-q)+(d-1)+q
   return s*d*d*q/(N*D)
  assert abs(at(A,B)/(k/B)-1)<F(1,100)
  assert abs(at(B,A)/(A/k)-1)<F(1,100)
print("six exact isotropic-volume/contrast tests: spectral constants and coated sensitivity")
print("PASS")
