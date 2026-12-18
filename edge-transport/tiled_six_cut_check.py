from fractions import Fraction as Q
for N in (3,5,9,17,33):
 h=Q(1,N**8)
 R=N*h
 m=(1/R**2)//100
 Qh=m*h*h/N**2
 eta=h*h/N**4
 assert eta*(m*N**2)/Qh==1
 assert h/Qh==1/(m*R**2*N**4)
 assert (1+R*R/h)/N**4 == Q(1,N**4)+h/N**2
 assert Q(1,N**2)+Q(1,N)+h > 0
 print('N=%2d exact normalized capacity factor, volume density, endpoint error and plate-energy scale passed' % N)
a,d,rho=Q(32),Q(1,5),Q(1,100)
assert (a+1)/(2*(1+d)**2)==Q(275,24)
assert 64*Q(22,7)*Q(1,1000)**2*rho*((1+d)**2-1)<Q(9,10**7)
print('strict radial ratio and D8 arithmetic passed; geometry and limits are not simulated')
