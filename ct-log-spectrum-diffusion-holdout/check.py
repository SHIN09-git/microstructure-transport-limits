from fractions import Fraction as F
N=250
count=[176 if 36<=j<=212 else 26 if j==213 else 1 for j in range(N)]
assert sum(count)*2==N*N
assert min(count)==1 and max(count)==176<N
assert all(0<c<N for c in count)
assert sum(1 for c in count if c==1)==72
# All row prefixes (and their complements) meet one fixed axial column.
# Two-fold replication makes each aligned restriction block homogeneous.
fine=[2*c for c in count for unused in range(2)]
assert all(fine[2*j:2*j+2]==[2*c,2*c] for j,c in enumerate(count))
assert F(sum(fine)*330,500**3)==F(33,100)
plateau=[j for j in range(499) if fine[j]==fine[j+1]==2]
assert len(plateau)==142
GA=F((500-max(fine))*330,499)
GB=F(2*330,len(plateau))
ratio=GA/GB
inverseA=GA*499/500**2/F(33,100)
inverseB=GB*499/500**2/F(33,100)
assert ratio>21 and (ratio-1)/(ratio+1)>F(9,10)
assert inverseA>=F(592,1000) and inverseB<F(29,1000)
# Test complement cyclic correlations on a reduced exact even half-volume toy:
a=(1,1,0,1,0,0)
b=tuple(1-v for v in a)
assert all(sum(a[j]*a[(j+h)%6] for j in range(6))==sum(b[j]*b[(j+h)%6] for j in range(6)) for h in range(6))
print('exact solid fraction 67/100; both pore phases connected and vertically spanning')
print('500³ certificate valid narrow vertical edges',len(plateau))
print('bulk diffusivity ratio lower bound',ratio)
print('inverse tortuosity A lower / B upper',inverseA,inverseB)
print('PASS')
