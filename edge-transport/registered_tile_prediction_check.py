from fractions import Fraction as Q
def row(N):
 return [(i,j) for j in range(N) for i in (range(N) if j%2==0 else range(N-1,-1,-1))]
def segdist2(p,a,b):
 w=[b[i]-a[i] for i in range(2)]
 s=max(0,min(1,sum((p[i]-a[i])*w[i] for i in range(2))))
 return sum((p[i]-a[i]-s*w[i])**2 for i in range(2))
for N in (3,5,11,33):
 r=row(N); col=[(j,i) for i,j in r]
 p=(Q(5,4),Q(3,4))
 red=[(i+Q(1,4),j+Q(1,4)) for i,j in r]
 assert min(sum((p[k]-a[k])**2 for k in range(2)) for a in red)==Q(1,4)
 b=[(i+Q(3,4),j+Q(3,4)) for i,j in col]
 assert min(segdist2(p,b[k],b[k+1]) for k in range(0,N*N-1,2))>=Q(1,4)
 print('N=%2d: exact apex transverse squared clearance >=1/4 opposite configuration'%N)
eps=Q(1,8); p=Q(1,2)+2*eps
assert 16/(p*(1-p))<=128
print('Bernoulli chi-squared/KL bound factor 128 and protected probe distance passed')
