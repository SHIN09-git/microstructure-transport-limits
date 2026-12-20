from fractions import Fraction as Q
from itertools import combinations
N=1009
D=[(1,0,0),(0,1,0),(0,0,1)]
for i,j in combinations(range(3),2):
 for sign in (1,-1):
  D.append(tuple(int(k==i)+sign*int(k==j) for k in range(3)))
def cr(a,b):
 return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
count=0
for i,j in combinations(range(1,10),2):
 n=cr(D[i-1],D[j-1]); assert 0 < sum(k*k for k in n)<=4
 v=sum(n[k]*(i**(k+1)-j**(k+1)) for k in range(3))
 assert v%N;count+=1
print("Exact disjoint carrier pairs:",count)
r=Q(1,1000*N)
assert 6*r<Q(1,2*N)
assert 3*r<Q(1,20*N)
assert Q(3,2*128)+2*r<Q(1,20)
assert 9*64<10**3
for i,v in enumerate(D,1):
 assert any(v[k]==0 and i**(k+1)%N!=0 for k in range(3))
print("Exact packing, collars and grid-center clearances: PASS")
for a,b,c in [(Q(1),Q(3),Q(7)),(Q(-1,3),Q(9,2),Q(-7,5)),(Q(2,19),Q(-7,11),Q(1))]:
 assert ((a+b)/2+c)**2+((a+b)/2-c)**2==(a+b)**2/2+2*c*c
print("Exact full-strain matrix square identity: PASS")
