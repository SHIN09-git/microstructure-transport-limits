from fractions import Fraction as F
from math import log,sqrt

def limit(R,w):
    eps=1-w
    x=y=R
    for n in range(200000):
        Y=w*y+eps
        u=w*x/(w+eps*x)+eps*R
        v=Y/(w+eps*Y/R)
        if abs(x-u)+abs(y-v)<1e-14: break
        x,y=u,v
    a=1/(w+eps*x); b=1/(w+eps*(w*y+eps)/R)
    return 2+2*log(1/(w*b))/log(b/a),a,b

for R in (2.,5.,10.):
    goal=2*R/(R-1)
    estimates=[limit(R,w) for w in (.9,.99,.999)]
    assert all(0<a<1<b<1/w for (p,a,b),w in zip(estimates,(.9,.99,.999)))
    assert abs(estimates[-1][0]-goal)<.01
    assert abs(estimates[-1][0]-goal)<abs(estimates[0][0]-goal)
    print(f'R={R:g}: fixed-point exponent approaches 2R/(R-1)')

R=F(4)
def ratio(a):
    return (R-a)**2/(R*R+6*R*a+a*a)
a=F(1)
den=R*R+6*R*a+a*a
rp=(-2*(R-a)*den-(R-a)**2*(6*R+2*a))/den**2
assert rp<0
for h in [F(1,100),F(1,200),F(1,400)]:
    v=F(1,2)-rp*h/(8*ratio(a))
    ne=(2*v-1)*ratio(a)
    nt=v*ratio(a+h)-(1-v)*ratio(a)
    assert ne>0>nt and nt/ne < F(-9,10)
print('all auxiliary steering signs verified by exact rational arithmetic')
