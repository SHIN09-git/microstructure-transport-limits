import math
R=1.; r0=.5; fc=1.; L0=30.; m0=1.2; J0=-6.; tau=9.
shells=((.5,.75,2.,2.),(.75,1.,1.,9.))
e0=m0/math.sqrt(m0*L0)
es=[m/math.sqrt(m*L) for _,_,m,L in shells]
T=sum((b-a)/math.sqrt(m*L) for a,b,m,L in shells)
P=.25*(1+es[1]/es[0])
J=(r0/R)*fc*e0/((e0+es[0])*P)
target=tau*J*J
def run(p):
    u,v=R,0.
    rp=math.sqrt(p)
    for a,b,m,L in reversed(shells):
        e=m/math.sqrt(m*L)
        v-=m*u/(b*rp)
        ee=math.exp(-2*rp*(b-a)/math.sqrt(m*L))
        ch,sh=(1+ee)/2,(1-ee)/2
        u,v=ch*u+sh*v/e,e*sh*u+ch*v
        v+=m*u/(a*rp)
    k=rp/math.sqrt(m0*L0); z=k*r0
    d0=m0*(k/math.tanh(z)-1/r0)/rp
    th=d0/(d0+v/u)
    G=3*(1/(z*math.tanh(z))-1/(z*z))
    ap=L0*fc/(L0-J0*(th-1)*G)
    ybar=ap*(1+(th-1)*G)
    yRscaled=r0*th*ap/u
    vol=(r0/R)**3; w=fc/(L0+J0)
    gamma=tau/(1+tau*vol*fc*w)
    denominator=1-gamma*vol*w*ybar
    return (gamma*yRscaled*yRscaled/denominator)/target
assert abs(T-5/24)<1e-15
ratios=[run(float(p)) for p in (10**4,10**6,10**8,10**10)]
assert abs(ratios[-1]-1)<.0001 and abs(ratios[-1]-1)<abs(ratios[0]-1)/100, ratios
print('two outer layers: diffusion-weighted depth = 5/24')
print('scaled terminal ratios:', ' '.join(f'{x:.6f}' for x in ratios))
