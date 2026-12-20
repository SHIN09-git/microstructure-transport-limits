from fractions import Fraction as F
from math import comb

def prob_wrong(p,r):
    return sum(F(comb(r,k))*p**k*(1-p)**(r-k) for k in range(r//2+1,r+1))
# Geometric replication for dyadic bands: verify exact majority debias.
p=F(1,4)
reps={i:prob_wrong(p,17+32*i) for i in range(10)}
for i,q in reps.items():
    for bit in (0,1):
        mean=(1-q) if bit else q
        assert (mean-q)/(1-2*q)==bit
        if i:assert q < F(1,2)**(4*i)
print('exact majority debias checks',20)

def field(w,L,delta):
    R=[(-w,w)]
    for i in range(1,L+1):
        R += [(-w*2**i,-w*2**(i-1)),(w*2**(i-1),w*2**i)]
    rates=[F(1)]+[F(1,2)**i for i in range(1,L+1) for _ in range(2)]
    P=[x/sum(rates) for x in rates]
    mean=F(0);E2=F(0)
    for j,((l,u),s) in enumerate(zip(R,P)):
        i=(j+1)//2 if j else 0
        width=u-l;q=reps[i]
        if delta>=0: change=max(F(0),min(u,delta)-max(l,F(0)))
        else: change=-max(F(0),min(u,F(0))-max(l,delta))
        assert abs(change)<=width
        mean+=change
        E2+=width**2/s*(q*(1-q)/(1-2*q)**2+abs(change)/width)
    assert mean==delta
    return E2

cases=0
for L in range(2,9):
    w=F(1,2**L)
    N=F(0);e=F(0)
    for i in range(L+1):
        h=w*(2**i)
        pr=F(1,2)**(7*i)
        for s in (-1,1):
            e+=pr*field(w,L,s*h)/2
            cases+=1
        N+=pr
    assert e/N < 20*w*w
print('dyadic signed residual exact expectation and tail-controlled second moment cases',cases)
# Coarse-heavy repetitions stay linear in the number of finest planar nodes.
for L in range(2,20):
    assert sum(4**j*(1+L-j) for j in range(L+1)) < 2*4**L
print('multilevel sample-count inequality',18)
n=17;q=prob_wrong(F(1,4),n);qhat=prob_wrong(F(13,50),n)
for bit in (0,1):
    for ref in (0,1):
        mean=lambda b: q+(1-2*q)*b
        ratio=(1-2*q)/(1-2*qhat)
        assert (mean(bit)-mean(ref))/(1-2*qhat)==ratio*(bit-ref)
assert prob_wrong(F(49,100),n)<F(1,2)
print('paired reference cancels additive bias with miscalibrated flip rate')
print('PASS')
