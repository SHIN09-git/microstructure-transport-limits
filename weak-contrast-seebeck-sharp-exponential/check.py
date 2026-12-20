from math import atan, ceil, cos, sin, pi, hypot

def dot(a,b): return a[0]*b[0]+a[1]*b[1]
def act(K,x): return tuple(dot(row,x) for row in K)
def mul(x,c): return tuple(t*c for t in x)
def add(a,b): return tuple(x+y for x,y in zip(a,b))

def local(K, host, n, g, w):
    v=dot(g,n)
    t=add(g,mul(n,-v))
    a=dot(n,act(K,n))
    b=dot(n,act(K,t))
    j=(v+w*b/a)/(w/a+(1-w)/host)
    gi=add(t,mul(n,(j-b)/a))
    go=add(t,mul(n,j/host))
    flux=add(mul(act(K,gi),w),mul(go,(1-w)*host))
    return gi,flux

for h in (0.5,.2,.1,.05,.02):
    R=1+h; phi=atan(h/(2+h)); N=ceil((2*pi/3)/phi)
    ks=[1 if j%2==0 else R for j in range(N+1)]
    ns={}; v=(1.,0.); w=.001
    for j in range(N,0,-1):
        r=ks[j]/ks[j-1]; c=(1 if r>1 else -1)*pi/4
        n=((v[0]*cos(c)-v[1]*sin(c))/hypot(*v),(v[0]*sin(c)+v[1]*cos(c))/hypot(*v))
        ns[j]=n; v=add(v,mul(n,(r-1)*dot(n,v)))
    K=((1.,0.),(0.,1.)); levels={0:K}
    for j in range(1,N+1):
        _,x=local(K,ks[j],ns[j],(1.,0.),w)
        _,y=local(K,ks[j],ns[j],(0.,1.),w)
        K=tuple(zip(x,y)); levels[j]=K
    g=(1.,0.)
    for j in range(N,0,-1):
        g,_=local(levels[j-1],ks[j],ns[j],g,w)
    assert N<=14/h and g[0]<-.4 and hypot(g[0]-v[0],g[1]-v[1])<.02
    print(f'h={h:g}, rank={N}: normalized target x-gradient is below -0.4')
