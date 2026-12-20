from math import pi, sqrt
from fractions import Fraction as F
# Dimensionless consistency example for the asymptotic filler parameters.
vmin=F(1,100000);amin=F(1,100);amax=F(1,50)
box=F(1,1000);tp=F(1,100000)
# Choose Lambda by 4 pi box tp^2 / Lambda^3 = 2*amax.
Lam=(4*pi*float(box*tp*tp/(2*amax)))**(1/3)
tm=float(tp)*sqrt(float(amin/(16*amax)))
eta=1e-10
area_hi=4*pi*float(box)*float(tp)**2/Lam**3
area_lo=4*pi*float(box)*tm**2/Lam**3
vol_hi=area_hi*float(tp)/3
assert 2*float(tp)<Lam/10
assert area_hi>float(amax) and area_lo<float(amin)/4
assert vol_hi<float(vmin)/4 and eta<tm/1000
print("reference weak bounds",float(vmin),float(amin),float(amax))
print("filler leading area brackets",round(area_lo,10),round(area_hi,10))
print("filler leading volume high",format(vol_hi,".10g"))
for j in (4,8,16):
    h=F(1,j)
    print(j,"spectral ratio order",h**(-14),"isotropic ratio order",h**(-6))
print("arithmetic illustration only; exact equality is from the continuous parameter argument")
