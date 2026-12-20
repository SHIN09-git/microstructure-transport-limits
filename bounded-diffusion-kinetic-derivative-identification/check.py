from fractions import Fraction as F
from math import factorial
p=[F(4**j,factorial(2*j+1)) for j in range(7)]
inv=[F(1)]
for k in range(1,len(p)):
 inv.append(-sum(p[i]*inv[k-i] for i in range(1,k+1)))
assert inv[1]==-F(2,3) and all((-1)**k*inv[k]>0 for k in range(1,7))
phi=[None]+[-v for v in inv[1:]]
for k in range(2,8):
 z=sum(phi[i]*phi[k-i] for i in range(1,k))
 assert (-1)**k*z>0
for q,z in [(F(1,3),F(1,2)),(F(1,7),F(2,3))]:
 plane=(1-q)/(1+q)
 sphere=(1+q)/(1-q)-z
 double=(1+q*q)/(1-q*q)-z/2
 assert plane*plane-2*double*double+sphere*sphere==(plane-sphere)**2/2
print('first six strictly alternating kernel coefficients; first square coefficient',phi[1]**2)
print('exact residual is a positive half-square after subtracting the effective sphere')
print('PASS')
