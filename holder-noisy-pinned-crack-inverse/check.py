from math import cos,cosh,sinh,pi,sqrt

def mul(A,B):
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) for col in zip(*B)) for row in A)
def M(a,t):
    c,s=cosh(t),sinh(t)
    return ((c,s/a),(a*s,c))
def cell(N,b,phase):
    n=512
    u=((1.,0.),(0.,1.))
    amp=.2*N**(-b)
    for j in range(n):
        a=2+amp*cos(2*pi*((j+.5)/n+phase))
        u=mul(M(a,1/(N*.6*n)),u)
    return u
for b in (.5,1.):
    old=None
    for N in (8,16,32,64,128):
        P,Q=cell(N,b,0),cell(N,b,.5)
        tr=P[0][0]+P[1][1]; tr2=Q[0][0]+Q[1][1]
        assert abs(tr-tr2)<2e-12
        Delta=sqrt((tr-2)*(tr+2))
        signal=.5*Delta*abs(1/P[0][1]-1/Q[0][1])
        assert .01<signal*N**(b+2)<2
        if old:
            assert .96<(old/signal)/(2**(b+2))<1.04
        old=signal
    print(f'beta={b:g}: nonlinear matched-trace scan differences have the predicted scale')
