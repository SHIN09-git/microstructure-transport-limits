from fractions import Fraction as F
for n in (150,250,350,950,1950):
 p=[1]*n
 p[0]=p[1]=p[-1]=n//2
 p[n//2]=n-1
 todo=(n*n//2-sum(p))//2
 for j in range(1,n//2-1):
  w=min(n-min(22*n//125,1+12*j),todo+1)
  todo-=w-1;p[n//2-j]=p[n//2+j]=w
 assert todo==0 and sum(p)==n*n//2
 assert min(p)==1 and max(p)==n-1
 assert all(p[z]==p[-z%n] for z in range(n))
 # A wall patch depth is centered in [1/2,1/2+1/n].
 z0=F(1,2)+F(1,4*n);z1=F(1,2)+F(3,4*n)
 for j in range(n):
  far=max(abs(F(j,n)-z0),abs(F(j+1,n)-z1),
          abs(F(j,n)-z1),abs(F(j+1,n)-z0))
  assert far/10 < F(n-p[j],n)
 assert sum(p[j]==1 for j in range(2,n//2))>F(1,8)*n
mass=F(1,20)*F(1,20)*F(1,5)/(F(22,7)*(1+F(2,100))**2)
assert mass>F(1,7000)
print('matched-cut wall-route geometry and sleeve length: five exact cases')
print('single-hemisphere cosine mass >1/7000 for the selected ray rectangle')
print('PASS')
