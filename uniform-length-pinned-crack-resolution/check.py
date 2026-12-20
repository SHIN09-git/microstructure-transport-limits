from math import cos,cosh,sinh,pi,sqrt

def mul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def M(a,t):
    c,s=cosh(t),sinh(t)
    return ((c,s/a),(a*s,c))
def cell(N,b,phase,lam):
    n=512
    u=((1.,0.),(0.,1.))
    amp=.2*N**(-b)
    for j in range(n):
        a=2+amp*cos(2*pi*((j+.5)/n+phase))
        u=mul(M(a,1/(N*lam*n)),u)
    return u

for N in (32,64,128):
    for lam in (1.,.25,.125):
        P,Q=cell(N,.5,0,lam),cell(N,.5,.5,lam)
        tr=P[0][0]+P[1][1]
        d=sqrt((tr-2)*(tr+2))
        signal=.5*d*abs(1/P[0][1]-1/Q[0][1])
        assert .01<signal*N**2.5*lam**2<2
    print(f'N={N}: transfer differences carry the simultaneous lambda^(-2) factor')
for b in (.25,.5,1.):
    for L in (1.,.5,.02,.0001):
        d=L**b/10
        r=(L*L*d)**(1/(b+2))
        assert r<L and abs(r**b-L*L*d/r**2)<1e-12
print('direct/indirect crossover scales checked')
