from fractions import Fraction as F
rates=[1,4,16]; v=[F(1,4),F(1,2),F(1,4)]
M=sum(x*p for x,p in zip(rates,v))
q=[sum(F(x*y,x+y)*p for y,p in zip(rates,v)) for x in rates]
rho=[2*p*m/x for x,p,m in zip(rates,v,q)]
assert sum(rho)==1
assert all(F(1,2)<=t<=M for t in q)
for p in range(1,8):
    left=sum(x**p*w for x,w in zip(rates,v))
    right=sum(x**(p+1)*w for x,w in zip(rates,rho))
    assert left<=right<=2*M*left
print('seven moment orders obey the exact one-power shift and two-sided bounds')
for x in rates:
    dx=sum(F(y*y,(x+y)**2)*p for y,p in zip(rates,v))
    assert 0<=dx<=M/x
print('kernel derivative envelope checked at the three rates')
