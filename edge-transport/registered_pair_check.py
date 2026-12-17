from matched_cut_check import make
from random import Random
from itertools import product
from fractions import Fraction

def layout(L):
    P,U,B=make(L)
    P=set(P)
    def value(p):
        x,y,z=p
        if x<L//2:return int((y,z)!=B and not (x==0 and (y,z) in U))
        return int((x,y,z) in P)
    return value

def predict(ask,L):
    t=L//2;S=range(0,L,L//16)
    votes=0
    for y in S:
        b0,b1=ask(0,y,0),ask(t,y,0)
        if b0==b1: continue
        l,r=(0,t) if b0==0 else (t,L)
        while r-l>1:
            m=(r+l)//2
            if ask(m,y,0):r=m
            else:l=m
        zeros=0
        for a,b in product(S,repeat=2):
            if not ask(r%L,a,b):
                zeros+=1
                if zeros>=2:break
        votes+=zeros>=2
    return int(votes<9)

def exhaustive(L):
    P,U,B=make(L)
    yz={p[1:] for p in P}|U|{B}
    S=range(0,L,L//16)
    w=min(sum((y,z) not in yz for y in [(j-g)%L for j in S])
        for g,z in product(range(L),repeat=2))
    assert w>=9
    um={(y,z) for y,z in U}
    bu=[[[i for i in S if (i-g)%L==y] for g in range(L)] for y in range(L)]
    def ng(g,h):
        return sum(bool(bu[y][g]) and bool(bu[z][h]) for y,z in um)
    f=min(ng(g,h) for g,h in product(range(L),repeat=2))
    assert f>=4
    print(f"L={L}: all {L*L} transverse shifts: >= {w} clean lines, >= {f} sampled notch cells")
def decisions(L,N,seed):
    f=layout(L);rng=Random(seed)
    t=L//2
    for _ in range(N):
        g=tuple(rng.randrange(L) for _ in range(3))
        for k in (0,1):
            def ask(x,y,z):
                return f(((x-g[0]+k*t)%L,(y-g[1])%L,(z-g[2])%L))^k
            assert predict(ask,L)==k
    print(f"L={L}: PASS {2*N} translated full-decision runs")
if __name__=='__main__':
    exhaustive(48)
    for L in (48,96,240,1008):
        decisions(L,120,193)
        M=L*L//48+3*L//4-3
        print(f"L={L}: at confidence 0.9, nonadaptive lower {Fraction(4,5)*L**3/(4*M)}")
