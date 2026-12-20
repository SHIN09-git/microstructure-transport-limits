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
    return ref, vals([int(z<=R(1,2)) for z in x])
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
source5,mass5=source(R('1.8'))
source6,mass6=source(R('3'))
certs=[
    ('005 lower',source5,False,R('-0.00235621574'),data('0.22239975486 -0.40598305377 0.70900450178 -0.72516813058 0 0.65881558007 0 -0.65516824672 0 0.30319185925')),
    ('005 upper',source5,True,R('0.20864394252'),data('-1.56520228391 16.67966239716 -44.41912502941 53.01854164047 0 -53.71460606691 0 55.43503581238 0 -26.08993299635')),
    ('006 upper',source6,True,R('0.00012664609'),data('7.61436060452 -4.03125268923 0 1.22228677871 0 -0.61149872005 0 0 0.43702705256 -0.25502024175'))]
bounds=[]
for title,obs,upper,c0,c in certs:
    count=0
    for a,b,th in [(R(0),R(1,4),R(1)),(R(1,4),R(64),R(0))]:
        count+=cert(poly(c0,c,th,1 if upper else -1),a,b)
    value=cap(obs,c0,c,upper)
    bounds.append(value)
    print(title, f'{100*float(value):.7f}% central mass',count,'exact Bernstein leaves')
assert bounds[0]>R('.00046') and bounds[1]<R('.01654') and bounds[2]<R('.000022')
# Onset feasibility at 1.7 by exact rounded atom witness.
atoms=data('1.7 2.61 2.6175 3.515 3.5275')
p=list(data('0.027072873328 0.225079138897 0.293839241319 0.371626502134'))
p.append(1-sum(p))
assert min(p)>0
worst=R(0)
for v,u,(l,h) in zip(w,s,source6):
    z=sum(v*p0/(u+x*x) for p0,x in zip(p,atoms))
    worst=max(worst,abs(z-l),abs(z-h))
assert worst<R('0.00000065')
print(f'006 onset 1.7 feasible: max Matsubara discrepancy {float(worst):.12f}')
# Separating functional for all continuum measures supported at |x| >= 1.8.
c0=R('.000135883714879662')
c=data('-0.47107884632152 0 0.24292072955157 0 -0.15253522638301 0 0 0.09152843402262 0 -0.04193676372127')
n=cert(poly(c0,c,R(0),1),R('3.24'),R(64))
sep=cap(source6,c0,c,True)
assert sep<R('-0.00000015')
print(f'006 onset >=1.8 impossible: expectation <= {float(sep):.12f}',n,'exact Bernstein leaves')
print('all source Gaussian weights, reference responses, and candidate residual signs enclosed rationally')
