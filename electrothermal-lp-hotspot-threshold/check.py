from fractions import Fraction as F
for d,p in [(3,F(2)),(3,F(3)),(4,F(3)),(5,F(4)),(6,F(8))]:
 a=2-F(d)/p; b=F(d-2,2)
 assert a>0
 e=a/(2*(a+b)); r=b/(a+b)
 assert e==a/(d+2-2*F(d)/p)
 assert r+2*e==1
 # Bump m = R sigma^(d(1-1/p)); E ~ m^2 sigma^(2-d).
 peak_sigma=d*(1-1/p)+(2-d)
 energy_sigma=2*d*(1-1/p)+(2-d)
 assert e*energy_sigma==peak_sigma
 print('dimension',d,'p',p,'optimal energy exponent',e)
print('PASS')
