from fractions import Fraction as Q
for U in (Q(1,5),Q(3,10),Q(1),Q(23,17),Q(8)):
 p=1/(U*(U+2))
 assert (U+1)**2==1+1/p
 assert 1/(2*p+1/(2+U))==U
print("Exact positive RC ladder fixed point: PASS")
for disc in (Q(0),Q(1,7),Q(2,3),Q(1)):
 lo=(1-disc)/2; hi=(1+disc)/2
 a=(1-disc**2)/4
 assert lo*hi==a and lo+hi==1 and 0<=lo<=hi<=1
 mid=(lo+hi)/2; rad=(hi-lo)/2
 mt2=mid*mid+rad*rad/2
 mt3=mid**3+3*mid*rad*rad/2
 assert 1-mid==Q(1,2)
 assert mid-mt2==Q(1,8)+a/2
 assert mt2-mt3==Q(1,16)+a/4
print("Exact arcsine relaxation mass and first two moments: PASS")
