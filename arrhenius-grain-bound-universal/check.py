from fractions import Fraction as F
for a,b in ((F(26,100),F(7,1000)),(F(1),F(1,5)),(F(17),F(2))):
 for j in range(1,32):
  K=b+(a-b)*F(j,32)
  u=(K-b)/(a-b);v=1-u
  l=b*v/K;r=v
  H=lambda t:a*u*u/(K*(1-t))+b*v*v/(K*t)
  assert 0<l<r<1 and H(l)==H(r)==1 and H((l+r)/2)<1
  # Arithmetic and harmonic layer predictions.
  assert a*(1-v)+b*v==K
  h=b*v/K
  assert 1/((1-h)/a+h/b)==K
a,b,K=F(26,100),F(7,1000),F(1,10)
lo=F(1,5)+F(3,20)*b*(a-K)/(K*(a-b))
hi=F(1,5)+F(3,20)*(a-K)/(a-b)
assert F(2066,10000)<lo<F(2067,10000) and F(2948,10000)<hi<F(2949,10000)
print("93 exact slope-envelope cases; 300 C illustrative inputs")
print("bounds (eV):",float(lo),float(hi))
print("PASS")
