from fractions import Fraction as F
from math import factorial,isqrt

def iv(x): return x if isinstance(x,tuple) else (F(x),F(x))
def add(a,b): a,b=iv(a),iv(b); return (a[0]+b[0],a[1]+b[1])
def neg(a): l,u=iv(a);return(-u,-l)
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    z=[x*y for x in iv(a) for y in iv(b)]
    return min(z),max(z)
def inv(a):
    l,u=iv(a); assert l*u>0
    return 1/u,1/l
def div(a,b): return mul(a,inv(b))
def sq(a):
    l,u=iv(a)
    return (min(l*l,u*u) if l*u>0 else F(0),max(l*l,u*u))
def root(a):
    l,u=iv(a);assert l>=0
    D=10**36
    low=lambda x:F(isqrt(x.numerator*D**2//x.denominator),D)
    return low(l),low(u)+F(1,D)
def exp(x):
    assert 0<=x<=16
    n=100
    s=sum((x**k/factorial(k) for k in range(n+1)),F(0))
    return s,s+x**(n+1)/factorial(n+1)/(1-x/F(n+2))
def phase(a,x):
    u=exp(x); v=inv(u)
    c=div(add(u,v),2);s=div(sub(u,v),2)
    return ((c,div(s,a)),(mul(s,a),c))
def mult(a,b):
    return tuple(tuple(add(mul(a[i][0],b[0][j]),mul(a[i][1],b[1][j])) for j in range(2)) for i in range(2))
seq=[(1,F(3,25)),(10,F(7,25)),(1,F(1,5)),(10,F(1,5)),(1,F(4,25)),(10,F(1,25))]
expected=[[(148,149),(119,120),(128,129)],[(307,308),(313,314),(300,301)]]
for im,lam in enumerate((F(9,100),F(1))):
    mats=[phase(a,l/lam) for a,l in seq]
    for ii,k in enumerate((0,2,4)):
        a,L=seq[k];rest=((1,0),(0,1))
        for j in range(1,len(seq)):rest=mult(mats[(k+j)%len(seq)],rest)
        P=mult(rest,mats[k]);last=mult(mats[k],rest)
        W=root(sub(sq(add(P[0][0],P[1][1])),4))
        A=div(add(P[0][1],div(P[1][0],a*a)),2)
        B=div(sub(P[0][1],div(P[1][0],a*a)),2)
        C=div(sub(P[1][1],P[0][0]),2*a)
        qs=[P[0][1],last[0][1]]
        assert B[0]>0 or B[1]<0
        if B[1]<0:
            p=div(neg(C),B);v=exp(4*L/lam);tanh=div(sub(v,1),add(v,1))
            if p[0]>0 and p[1]<tanh[0]:qs.append(sub(A,root(sub(sq(B),sq(C)))))
            else: assert p[1]<0 or p[0]>tanh[1]
        best=(max(q[0] for q in qs),max(q[1] for q in qs))
        es=div(W,mul(2,best));lo,hi=expected[im][ii]
        assert F(lo,100)<es[0]<=es[1]<F(hi,100)
        print(f'lambda={lam}, weak layer {ii+1}: exact enclosure ({lo/100:.2f},{hi/100:.2f})')
