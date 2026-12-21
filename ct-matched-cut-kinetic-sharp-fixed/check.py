from fractions import Fraction as F
for J in (4,7,10,15):
 hs=[2**j for j in range(4,J+4)]
 assert all(5*a<3*b for a,b in zip(hs[:-1],hs[1:]))
 assert 2<F(3,4)*hs[0]
 assert all(h%4==0 for h in hs)
for n in (250,350,950,1950,4950):
 p=[1]*n;p[0]=p[1]=p[-1]=n//2;p[n//2]=n-1
 t=(n*n//2-sum(p))//2
 W=n-22*n//125
 for j in range(1,n//2-1):
  b=min(n-min(22*n//125,1+12*j),t+1);t-=b-1
  p[n//2-j]=p[n//2+j]=b
 run=[z for z in range(n) if p[z]>=W]
 assert run==list(range(run[0],run[-1]+1))
 assert all(p[z]==W for z in range((35*n+99)//100,(40*n)//100))
 assert run[0]>n//9 and run[-1]<(8*n)//9
print('four exact disjoint dyadic flight bands')
print('five matched-cut middle bridges with a physical plateau wall')
print('PASS')
