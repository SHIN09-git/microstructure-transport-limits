from math import pi, cos, sin, atan, atan2, tan, ceil, hypot, log

def dot(a,b): return sum(x*y for x,y in zip(a,b))
def act(A,x): return tuple(dot(row,x) for row in A)
def mul(x,c): return tuple(c*t for t in x)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def local(K,host,n,g,w):
    v=dot(n,g); t=add(g,mul(n,-v))
    a=dot(n,act(K,n)); b=dot(n,act(K,t))
    j=(v+w*b/a)/(w/a+(1-w)/host)
    gi=add(t,mul(n,(j-b)/a)); go=add(t,mul(n,j/host))
    return gi,add(mul(act(K,gi),w),mul(go,(1-w)*host))

def turn(d,r,alpha=.55,w=.0001):
    R=1+d; N=ceil(2.5*pi/(pi/4-atan(1/R)))
    φ=alpha-atan(tan(alpha)/R)
    n={}; θ=0.
    for j in range(N,0,-1):
        a=θ+alpha-(pi/2 if j%2==0 else 0)
        n[j]=(cos(a),sin(a)); θ+=φ
    levels={0:((1.,0.),(0.,1.))}
    for j in range(1,N+1):
        k=r if j%2 else 1.
        _,a=local(levels[j-1],k,n[j],(1.,0.),w)
        _,b=local(levels[j-1],k,n[j],(0.,1.),w)
        levels[j]=tuple(zip(a,b))
    g=(1.,0.); th=0.
    for j in range(N,0,-1):
        g2,_=local(levels[j-1],r if j%2 else 1.,n[j],g,w)
        th+=atan2(g[0]*g2[1]-g[1]*g2[0],dot(g,g2)); g=g2
    return th
for d in (.1,.05,.02):
    R=1+d
    base=turn(d,R)
    assert turn(d,R,pi/12)<2*pi<turn(d,R,pi/4)
    for rho in (.01,.001,.0001):
        extra=turn(d,R*(1+d*rho))-base
        assert .1*rho<extra<20*rho
    # Ratio bound from the retained orthogonal pair near each host endpoint.
    w=.05
    a_upper=1/(w+(1-w)*(R-w*d))
    b_lower=1/(w+(1-w)*(1+w*d)/R)
    assert log(b_lower/a_upper)>.1*d
    print(f'd={d:g}: steering sensitivity and orthogonal amplification pass')
