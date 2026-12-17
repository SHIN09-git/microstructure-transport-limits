from itertools import permutations,product
from fractions import Fraction as F
from collections import Counter

L=256;h=128;C=26;c=10**6;N=L**3
def site(q):
    a,b,j=sorted(abs((p+h)%L-h) for p in q)
    core=j<C or (b>24 and (8*j+a,j,b,a)<=(861,105,42,21))
    axis=(b==0 and j!=C) or (a==0 and (b,j) in ((2,26),(1,27),(2,27)))
    cone=any(max(abs(y-64),abs(z-64))<=min(27,h-x)
             for x,y,z in ((a,b,j),(b,j,a),(j,a,b)))
    rail=a==b==8
    common=core or axis or (j<h and (cone or rail))
    return int(common or cone),int(common or rail)
def orb(v):
    return {tuple(s*pi%L for s,pi in zip(sign,p))
            for sign in product((-1,1),repeat=3) for p in permutations(v)}
W=orb((128,64,64)); R=orb((128,8,8))
assert len(W)==len(R)==12 and not W&R
D=W|R
for p in D:
    i=p.index(h)
    assert site(p)==((1,0) if p in W else (0,1))
    for j,k in product(range(3),(-1,1)):
        q=tuple((u+(k if jj==j else 0))%L for jj,u in enumerate(p))
        assert site(q)==((1,1) if i==j else (0,0))
print("24 gate centers and all 144 original axial/lateral face-neighbor labels verified")
WIT=[
 [(0,0,3),(1,1,2),(2,4,4),(3,5,5),(4,3,1),(5,2,0)],
 [(0,0,2),(1,2,7),(2,3,1),(3,7,6),(4,1,3),(5,4,4),(6,5,0),(7,6,5)]
]
for shifts in WIT:
    starts={tuple((u-v)%L for u,v in zip(p,d)) for p,d in product(D,shifts)}
    assert len(starts)==len(D)*len(shifts)
    hist=[Counter(),Counter()]
    for p in starts:
        pts=[tuple((u+v)%L for u,v in zip(p,d)) for d in shifts]
        assert sum(q in D for q in pts)==1
        table=[site(q) for q in pts]
        for k in (0,1):
            hist[k][tuple(row[k] for row in table)]+=1
    assert set(hist[0]).isdisjoint(hist[1])
    print(f"exact integer witness order {len(shifts)}: {len(starts)} distinct origins with one gate each")
r=F(55,2)
H=F(L,4)*(1+F(5,6)*(2-1/r)+(L-2*r)/(4*r*r))
C0=F(c+1,2)
B0=F(29159480330933588459687023,276495182300651833655296000000)
d0=F(41,2)
D0=F(201,2)
assert F(127,2)>d0 and F(255,2)>F(49,2)
assert (D0-d0)/(F(49,2)-F(17,2))==5
assert C0>1+F(5*(c-1),L*L)
assert F(5*(c-1),1)/(2*D0*L)>1+F(5*(c-1),L*L)
for n,target in ((128,F(5397462,10**5)),(256,F(5461808,10**5)),(512,F(5478,100)),(1024,F(5482,100)),(2048,F(5483196,10**5))):
    mu=F(1,n);d=mu*mu
    q=(1-2*d)*mu*mu+2*d*(1+mu+mu*mu)/3
    assert 0<q< F(1,2)
    assert 2*q-F(4,3)*q*q>=q # the physical root rho is <= 2q
    lam=1-4*q
    assert lam>0 and -F(1,2)+F(3,4)*2*q < -lam/2
    assert F(1,4)-F(3,4)*mu>0 and mu<1-2*q
    assert (1-mu)/d>4*q # the N end collars narrow faster than W
    Hnew=H/lam**2
    A=(Hnew+C0-2)/(Hnew*C0-1)
    B=B0+4*q*(L*L+2)/N
    assert A/B>target, (n,A/B,target)
    print(f"mu=1/{n}, narrow volume {q}, exact certified ratio > {target}, decimal {float(A/B):.12f}")
