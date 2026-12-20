from fractions import Fraction as F
e=F(1,100); p=1; t=4; L=2; r=1+e; a=1-e; s=2
assert 1<r<t<t*L and 1<L<t<t*r
Hres1=(t-r)/(p*(t*L-r)); Hres2=t*(t*r-1)/(p*(t*r-L))
assert 3*Hres1>e/a and 3*Hres2>t*e/a
shape=lambda u: 1+u*e/F(s+u)
N=shape(1)*shape(t)
A1=a*shape(1); A2=a*shape(t)
B1=p*e*shape(1)*(s+t*L)/F(s+t); B2=p*e*shape(t)*(s+L)/F(s+1)
assert A1+B1==A2+B2==N
K1=1/B1-1/(3*A1); K2=1/B2-1/(3*A2)
assert K2/K1>F(124,100) and abs(B1-B2)<2*e
K0=1/(p*e*r*L)-1/(3*a*r)
Kinf=1/(p*e)-1/(3*a)
assert K0>0 and Kinf>0
print("matched scalar normal compliance at s=2:",N)
print("rational absolute lateral difference:",abs(B1-B2))
print("rational bulk ratio exceeds 1.24:",K2/K1)
print("PASS")
