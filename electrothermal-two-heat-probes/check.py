from fractions import Fraction as F
from math import gcd
N=12
a,b={0,1,4,6},{0,1,3,7}
w=[F(1),F(3,2)]
for _ in range(2,7):w.append(3*w[-1]-w[-2])
den=3*w[6]-2*w[5]
g=[w[6-min(j,N-j)]/den for j in range(N)]
y=lambda A:sum((1+(j in A))*g[j] for j in range(N))
assert y(a)==F(587,360) and y(b)==F(593,360)
for n in range(3,31):
 kmax=(n-1)//2
 assert all((2*k)%n for k in range(1,kmax+1))
 for d in range(1,n):
  if gcd(d,n)==1:assert all((2*k*d)%n for k in range(1,kmax+1))
assert any((2*k*3)%12==0 for k in range(1,6))
print('one anchored thermal readout distinguishes exact example:',y(a),y(b))
print('adjacent two-port phase condition checked across both size parities')
print('PASS')
