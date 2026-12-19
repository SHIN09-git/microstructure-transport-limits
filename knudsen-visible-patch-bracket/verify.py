from fractions import Fraction as F
from math import factorial

short=F(10,4)*200**2
grazing=2*200**2
offset=2*2*10**2
regular=160+8*(F(5,2)+4)
total=short+grazing+offset+regular
assert total==180612 and total/2<100000

a,b,c,d=map(F,["1/10","1/5","3/10","2/5"])
mass=[a,b,c,d]
x=b/(a+b)
u=[0,1,x,x]
G=sum(mass[i]*mass[j]*(u[i]-u[j])**2 for i in range(4) for j in range(i))
assert G==F(1,15)==a*b/(a+b)
obs=sum(mass[i]*mass[j]*(u[i]-u[j])**2 for i in range(4) for j in range(4))
assert obs==2*G
assert sum(F(3**j,factorial(j)) for j in range(9))>20
assert F(3,20000)<F(123,10000)**2
print("oriented kernel deficit <= 180612*S*h; energy gap < 100000*S*h")
print("four-patch sphere normalized capacity 1/15, exact one-flight observable mean 2/15")
print("10000 independent flights at 95 percent: one-sided scalar mean margin < 0.0123")
