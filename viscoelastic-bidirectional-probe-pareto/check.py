from fractions import Fraction as F
def response(mu,w):
 return (sum(m*w*w/(w*w+r*r) for r,m in mu),sum(m*w*r/(w*w+r*r) for r,m in mu))
def power(k,j):
 p=(k-1)//2; d=2*(j-p)
 return F(d,d+k) if d>0 else F(0)
mu=[(F(2,3),F(1,5)),(F(3),F(4,5))]
for omega in map(F,['.01','1','7/3','50']):
 u,v=response(mu,omega)
 assert response([(1/r,m) for r,m in mu],1/omega)==(1-u,v)
for n in range(1,9):
 common=max(min(power(1,j),power(1,n-j)) for j in range(n+1))
 assert common==power(1,n//2)
 print('complex probe budget',n,'sharp common viscosity/onset exponent',common)
print('PASS')
