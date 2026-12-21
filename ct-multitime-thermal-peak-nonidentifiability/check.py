from fractions import Fraction as F
from math import comb, factorial, prod

def det(a):
 a=[list(map(F,r)) for r in a]
 p=F(1)
 for j in range(len(a)):
  k=next((k for k in range(j,len(a)) if a[k][j]),None)
  if k is None:return F(0)
  if k!=j:
   a[j],a[k]=a[k],a[j];p=-p
  pivot=a[j][j]
  p*=pivot
  for r in range(j+1,len(a)):
   if a[r][j]:
    fac=a[r][j]/pivot
    a[r]=[x-fac*y for x,y in zip(a[r],a[j])]
 return p

def exterior_green_coeff(n,k,R):
 # -1/(2n)*integral of s^(n+1)*w_k'(s)*d_s(s^n);
 # integrate by parts, apply radial Laplacian to the polynomial under s ds.
 p=2*n-2
 coef=F(n)
 for _ in range(k):
  if not p: return F(0)
  coef*=p*p
  p-=2
 return coef*R**(p+2)/(p+2)

def polynomial_reflected_coeff(n,k,R):
 if k==0:return R**(2*n)/2
 return R**(2*(n-k))*4**k*n*(n-k)*prod((n-j)**2 for j in range(1,k))/2
for R in (F(1,3),F(3,7),F(5,6)):
 for n in range(1,18):
  for k in range(10):
   assert exterior_green_coeff(n,k,R)==polynomial_reflected_coeff(n,k,R)
print('Radial Green/reflection coefficient: 510 exact tests, including n <= k modes')

for k in range(1,14):
 # D_x^(2k) delta times u_x, then delta'' = -D_y^2 delta
 # modulo Laplacians of distributions supported on the same line.
 a=sum(comb(2*k,j) for j in range(0,2*k+1,2))
 b=-sum(comb(2*k,j) for j in range(1,2*k+1,2))
 assert (a,b)==(2**(2*k-1),-2**(2*k-1))
print('Straight-edge even/odd distribution coefficients verified for 13 jet orders')

for xs in ((F(0),F(1,5), F(5,7),F(2)),(F(1,100),F(2,100),F(7,100))):
 for b in (F(0),F(1,2),F(1,13)):
  m=len(xs)
  M=[[a**k/factorial(k) if not b else ((a+b)**(k+1)-a**(k+1))/(b*factorial(k+1))
        for k in range(m)] for a in xs]
  assert det(M)==prod(xs[j]-xs[i] for i in range(m) for j in range(i+1,m))/prod(factorial(k) for k in range(m))
print('Instantaneous and finite rectangular-pulse time-jet determinants agree in 6 exact tests')
print('Arithmetic replay only; generic-time rank and exact continuum compensation are analytic.')
