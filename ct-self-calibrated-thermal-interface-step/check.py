from fractions import Fraction as F
from math import erfc,sqrt,log,exp
alpha=[F(4),F(9)]
cap=[F(3),F(5)]
ef=[cap[0]*2,cap[1]*3]
Tm=[F(3),F(7),F(9)]
Tp=[F(15),F(-2),F(21)]
Ts=[(ef[0]*a+ef[1]*b)/sum(ef) for a,b in zip(Tm,Tp)]
def obs(A,q):return [a+q*(b-a) for a,b in zip(A,Ts)]
for A in [Tm,Tp]:
 qs=[F(4,5),F(2,5),F(1,6)]
 y=[obs(A,q) for q in qs]
 slope=[(b-a)/(qs[1]-qs[0]) for a,b in zip(y[0],y[1])]
 origin=[a-qs[0]*b for a,b in zip(y[0],slope)]
 assert origin==A and [a+b for a,b in zip(origin,slope)]==Ts
j=0
r=(Ts[j]-Tm[j])/(Tp[j]-Ts[j])
assert r==ef[1]/ef[0] and r*F(2,3)==cap[1]/cap[0]
print('Exact step traces, relative effusivity and capacity recovery checked.')
x=[.5,1,1.8]
def ratio(a):
 q=[erfc(y/(2*sqrt(a))) for y in x]
 return (q[0]-q[1])/(q[1]-q[2])
v=[ratio(a) for a in [.09,.25,.5,1,2,4,9,16]]
assert all(a>b for a,b in zip(v,v[1:]))
print('The diffusivity ratio is strictly decreasing on eight illustrative samples; proof is the normalized Gaussian interval identity.')

Z=[.5,1.2,2.1]
def dd(q):
 return ((q[2]-q[1])/(Z[2]-Z[1])-(q[1]-q[0])/(Z[1]-Z[0]))/(Z[2]-Z[0])
beta=F(7,10)
base=dd([-log(z+float(beta)) for z in Z])
for C,d in [(F(4,3),F(5,2)),(F(2,7),F(11,8))]:
 logs=[log(float(C))-float(d)*z-log(z+float(beta)) for z in Z]
 assert abs(dd(logs)-base)<1.e-14
 line=[l+log(z+float(beta)) for l,z in zip(logs,Z)]
 assert abs((line[1]-line[0])/(Z[1]-Z[0])+float(d))<1.e-14
 assert abs(exp(line[0]+float(d)*Z[0])-float(C))<1.e-14
assert dd([-log(z+.2) for z in Z])>base>dd([-log(z+3) for z in Z])
print('Three Laplace rates eliminate the affine terms and recover the decay slope after contact curvature.')
print('No material images or temperature measurements were used.')

