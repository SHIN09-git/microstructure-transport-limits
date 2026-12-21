from fractions import Fraction as F
for n in (150,250,350,950,1950):
 p=[1]*n;p[0]=p[1]=p[-1]=n//2;p[n//2]=n-1
 t=(n*n//2-sum(p))//2
 for j in range(1,n//2-1):
  b=min(n-min(22*n//125,1+12*j),t+1); t-=b-1
  p[n//2-j]=p[n//2+j]=b
 assert t==0
 center=F(1,2)+F(1,2*n)
 for j in range(n):
    dist=max(abs(F(j,n)-center),abs(F(j+1,n)-center))
    assert F(n-p[j],n)>=F(1,10)*min(1,F(1,n)+dist)
for m in range(1,100):
 d=[F(1,m)-F(1,m+1)]*m+[F(-1,m+1)]
 assert sum(d)==0
 a=[sum(d[:i]) for i in range(1,m+1)]
 assert max(a)==1/F(m+1)
 assert sum(v*v for v in a)<=F(1,m)
for s in (F(1,4),F(1,12),F(3,100)):
 assert s**6/s**4==s**2
 assert s**5/s**3==s**2
print('five exact profile cones; 99 rational spreading checks')
print('volume-volume h^6/lambda^4 and electrode-volume h^5/lambda^3 have lambda^2 scaling')
print('PASS')
