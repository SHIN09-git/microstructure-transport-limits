from fractions import Fraction as F
from math import comb
R=F
def atan(x):
    a=sum((-1)**k*x**(2*k+1)/R(2*k+1) for k in range(40))
    b=a+x**81/81
    return a,b
a,b=atan(R(1,5)); c,d=atan(R(1,239))
pi0=R('3.14159265358979323846264338328')
assert pi0-R('1e-29') < 16*a-4*d < 16*b-4*c < pi0+R('1e-29')
w=[(2*n+1)*pi0/20 for n in range(10)]
s=[x*x for x in w]
eps=R('1.00000000000000000002e-6')
rounded=10**38
def flo(x):return R(x.numerator*rounded//x.denominator,rounded)
def cei(x):return -flo(-x)
def eminus(z):
    if z>=128:return R(0),R(1,2**128)
    u=z/128
    p=sum((-1)**i*u**i/R(__import__('math').factorial(i)) for i in range(24))
    q=p+u**24/__import__('math').factorial(24)
    lo,hi=flo(p),cei(q)
    for _ in range(7):lo,hi=flo(lo*lo),cei(hi*hi)
    return lo,hi
def source(center):
    x=[R(i,50) for i in range(401)]
    ranges=[]
    for i,z in enumerate(x):
        lo,hi=eminus(2*(z-center)**2); ll,hh=eminus(2*(z+center)**2)
        m=1 if i in (0,400) else 2
        ranges.append((m*(lo+ll),m*(hi+hh)))
    low=sum(a for a,b in ranges); high=sum(b for a,b in ranges)
    def vals(coeff):
        return sum(c*a for c,(a,b) in zip(coeff,ranges))/high,sum(c*b for c,(a,b) in zip(coeff,ranges))/low
    ref=[vals([v/(u+z*z) for z in x]) for v,u in zip(w,s)]
    assert max(b-a for a,b in ref)<R('1e-25')
    return ref, [vals([(z/8)**(2*j) for z in x]) for j in (1,2,3)]
def mul(a,b):
    y=[R(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,z in enumerate(b):y[i+j]+=x*z
    return y
Q=[R(1)]
for u in s:Q=mul(Q,[u,R(1)])
rest=[]
for i in range(10):
    p=[R(1)]
    for j,u in enumerate(s):
        if i!=j:p=mul(p,[u,R(1)])
    rest.append(p+[R(0)])
def poly(C0,C,threshold,sign):
    return [sign*((C0-threshold)*q+sum(a*v*p[j] for a,v,p in zip(C,w,rest))) for j,q in enumerate(Q)]
def bco(p,a,b):
    n=len(p)-1
    z=[sum(p[k]*comb(k,j)*a**(k-j) for k in range(j,n+1))*(b-a)**j for j in range(n+1)]
    return [sum(z[j]*R(comb(i,j),comb(n,j)) for j in range(i+1)) for i in range(n+1)]
def cert(p,a,b):
    stack=[(bco(p,a,b),0)]; accepted=0
    while stack:
        vals,depth=stack.pop()
        if min(vals)>=0:accepted+=1;continue
        if vals[0]<0 or vals[-1]<0 or depth>=30:raise AssertionError(('sign uncertainty',depth,float(min(vals)),float(vals[0]),float(vals[-1])))
        L=[vals[0]]; Rr=[vals[-1]]
        while len(vals)>1:
            vals=[(x+y)/2 for x,y in zip(vals,vals[1:])]
            L.append(vals[0]);Rr.append(vals[-1])
        stack.extend([(L,depth+1),(Rr[::-1],depth+1)])
    return accepted
def cap(source,c0,c,upper):
    return c0+sum(k*((hi+eps) if k>0 else (lo-eps)) if upper else k*((lo-eps) if k>0 else (hi+eps)) for k,(lo,hi) in zip(c,source))
def data(strings):return tuple(map(R,strings.split()))
obs,mom=source(R(3))
def witness(points,weights,mcount,et=R('9.3e-7'),mt=R('9.01e-7'),third=None):
    points=data(points); weights=list(data(weights)); weights+=[1-sum(weights)]
    assert len(points)==len(weights) and min(weights)>0
    def verify(expected,targets):
        return max(max(abs(c-a),abs(c-b)) for c,(a,b) in zip(expected,targets))
    v=verify([sum(v*p/(u+x*x) for x,p in zip(points,weights)) for v,u in zip(w,s)],obs)
    values=[sum(p*(x/8)**(2*j) for x,p in zip(points,weights)) for j in range(1,mcount+1)]
    m=verify(values,mom)
    assert v<et and verify(values[:2],mom[:2])<mt
    if third is None: assert m<mt
    else: assert verify(values[2:],mom[2:])<third
    print('feasible gap',points[0],mcount,'moments; maxima',f'{float(v):.12g}',f'{float(m):.12g}')
witness('1.75 2.6578 2.6588 3.5534 3.5548 8','0.034696238529011 0.328049004375624 0.221469372935926 0.017447983196494 0.398202317176436',2)
witness('1.7 2.5632 2.5636 3.3784 3.3796 4.3306 4.3318','0.025857454807317 0.111652517480620 0.332497958047066 0.248430895925809 0.253601914500880 0.010696941269324',3)
c0=R('-0.012821095249704')
c=data('-0.513508567104048 0 0.224961702045488 0 0 -0.141647756605911 0 0 0 0.119881974244553')
m=data('0.033875428324310 -0.052293847567925 0.035095053635831')
P=poly(c0,c,R(0),1)+[R(0)]*3
for j,a in enumerate(m,1):
    for i,z in enumerate(Q):
        P[i+j]+=a*z/64**j
numleaves=cert(P,R('3.0625'),R(64))
upper=cap(obs+mom,c0,c+m,True)
assert upper<R('-1.59e-7')
print('gap >= 1.75 with three moments impossible; signed upper',f'{float(upper):.12g}','Bernstein leaves',numleaves)
witness('1.75 2.6471666667 2.6473333333 3.5295 3.5296666667 5.8263333333 5.8265','0.0343181352694839 0.3546699230496432 0.1792261806603388 0.1464833606195381 0.2841723472183061 0.0004841961681040',3,R('1e-6'),R('1e-6'),R('12.75e-6'))
c0=R('-0.5824455377255156')
c=data('-79.436875426382386 0 39.403329579442179 0 -21.1618441774805319 0 0 0 7.8665454724105661 0')
m=data('1.4150695940394928 -1.8643647694277203 1')
P=poly(c0,c,R(0),1)+[R(0)]*3
for j,a in enumerate(m,1):
    for i,z in enumerate(Q):P[i+j]+=a*z/64**j
n=cert(P,R('3.0625'),R(64))
sep=cap(obs+mom[:2],c0,c+m[:2],True)+mom[2][1]+R('12.50e-6')
assert sep<R('-8.7e-8')
print('gap >= 1.75 with third tolerance 12.50e-6 impossible; signed upper',f'{float(sep):.12g}','Bernstein leaves',n)
print('PASS: all bounds checked with rational interval arithmetic')
