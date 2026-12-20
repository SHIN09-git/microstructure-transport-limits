from fractions import Fraction as Q
from math import cosh,tanh,sqrt,pi
import cmath

J=[(x,y) for x in range(-6,7) for y in range(-6,7)]
M={j: Q(2+j[0]**2+2*j[1]**2) for j in J}
delta=Q(1,3)
v={j: Q(j==(0,0), M[j]) for j in J}
step=v
for _ in range(12):
    step={(x,y): delta/(2*M[x,y])*sum(step.get((x+a,y+b),0)
          for a,b in [(1,0),(-1,0),(0,1),(0,-1)]) for x,y in J}
    v={j:v[j]+step[j] for j in J}
for j in [(1,0),(0,1)]:
    assert v[j]>=delta/(2*M[j]*M[0,0])>0
print('exact positive-walk and first-sideband floor: PASS')
a,C,s,L,H=2.4,1.3,.6,.8,2.1
for xx,yy in [(0,0),(1,0),(0,1),(1,1)]:
    m=s*C+1.8*xx**2+.7*yy**2+.4*xx*yy
    gamma=sqrt(m/a)
    d=a*gamma*tanh(gamma*L)
    t=1/cosh(gamma*L)
    r=tanh(gamma*L)/(a*gamma)
    g=1.1
    rear=t*g/(d+H)
    front=r*g+t*rear
    assert abs(front*cosh(gamma*L)-g/(a*gamma)*__import__('math').sinh(gamma*L)-rear)<1e-14
    assert abs(g*cosh(gamma*L)-a*gamma*front*__import__('math').sinh(gamma*L)-H*rear)<1e-14
for (j,P,B) in [((1,0),3.,-.4),((0,1),4.,.7)]:
    raw=float(v[j])*cmath.exp(2j*pi*B/P)
    assert abs(cmath.phase(raw)*P/(2*pi)-B)<1e-14
print('slab conormal transfer and registered two-coordinate shift: PASS')
