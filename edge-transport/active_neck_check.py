#!/usr/bin/env python3
"""Exact noiseless continuum point probes for the two-bridge family."""
from fractions import Fraction as F
from itertools import product
from vanishing_excess_check import paths
from joint_crossover_check import add,sub,mul
from minimal_carriers import MOVES

if not __debug__: raise SystemExit("Use assertions.")
KAP=F(1,8)
D0=F(1,16)
DIM=range(3)
DIR=[d for d in MOVES if sum(map(abs,d))==2]
def b(i):return tuple(int(j==i) for j in DIM)

class Phase:
    def __init__(self,L,shift,l):
        self.L=L;self.shift=shift;self.l=l
        self.H={tuple(x%L for x in p) for Q in paths(L//4) for p in Q}
        self.r3=KAP*KAP*F(9*L//4,32*len(self.H))*l*l
        assert self.r3<(D0/2)**3
        self.memo={}
    def query(self,p):
        L=self.L;p=tuple(x%L for x in p)
        if p in self.memo:return self.memo[p]
        q=sub(p,self.shift)
        idx=tuple(x//1 for x in q)
        f=sub(q,idx)
        if tuple(x%L for x in idx) in self.H:
            d2=sum((x-F(1,2))**2 for x in f)
            high=d2**3>=self.r3**2
        else:
            high=False
            for a in DIM:
                I=[i for i in DIM if i!=a]
                c=[int(f[i]>F(1,2)) for i in I]
                r2=sum((f[i]-s)**2 for i,s in zip(I,c))
                R=KAP*min(f[a],1-f[a])
                if r2>=(self.l*R)**2:continue
                phase=[]
                for s,t in ((-1,-1),(-1,0),(0,0),(0,-1)):
                    w=list(idx)
                    for i,j in zip(I,(s+c[0],t+c[1])):w[i]+=j
                    phase.append(tuple(x%L for x in w) in self.H)
                if all(a!=b for a,b in zip(phase,phase[1:]+phase[:1])):
                    high=True;break
        self.memo[p]=high
        return high

def find_box(L,Q):
    corners=[tuple(s*D0 for s in d) for d in product((-1,1),repeat=3)]
    for x in (F(0),F(1,2)):
        for a in range(8*L):
            for b in range(8*L):
                p=(x,F(a,8),F(b,8))
                if Q(p) and all(Q(add(p,v)) for v in corners):return p
    raise AssertionError("two-plane check found no high box")

def faces(p,Q,err):
    out=[]
    for i in DIM:
        f=[]
        for s in (-1,1):
            q=add(p,mul(b((i+1)%3),s*D0/2))
            if not Q(q):continue
            assert not Q(add(q,b(i)))
            lo,hi=F(0),F(1)
            while hi-lo>err:
                m=(lo+hi)/2
                if Q(add(q,mul(b(i),m))):lo=m
                else:hi=m
            f.append(q[i]+lo)
        assert f
        out.append(max(f))
    return tuple(out)

def classify(L,la,Q):
    p=find_box(L,Q)
    err=la*KAP/256
    f=faces(p,Q,err)
    center=tuple(x-F(1,2) for x in f)
    out=(F(1,8),0,0)
    assert Q(add(center,out))
    d=next(d for d in DIR if Q(add(add(center,d),out)))
    i,j=[k for k in DIM if d[k]]
    r=la*KAP/8
    probe=add(add(add(center,mul(d,F(1,2))),mul(b(i),r*d[i])),
              mul(b(j),-r*d[j]))
    return Q(probe),p,center,d

def main():
    tests=[(16,(F(0),F(0),F(0))),
           (16,(F(7,9),F(19,7),F(43,13))),
           (16,(F(1,4),F(1,8),F(15,2))),
           (16,(F(83,6),F(71,5),F(35,3))),
           (32,(F(19,7),F(13,5),F(14,9))),
           (32,(F(67,8),F(103,9),F(78,5)))]
    print("L shift queries_wide queries_thin certified_label_wide/thin")
    for L,t in tests:
        la=F(1,L);lb=F(1,2**L)
        assert lb<la/8
        a,b=Phase(L,t,la),Phase(L,t,lb)
        A,p,c,d=classify(L,la,a.query)
        B,q,e,f=classify(L,la,b.query)
        assert A and not B
        for P,C in ((p,c),(q,e)):
            true=tuple(t[i]+(P[i]-t[i])//1+F(1,2) for i in DIM)
            assert all(0<=x-y<=la*KAP/256 for x,y in zip(true,C))
        print(L,','.join(map(str,t)),len(a.memo),len(b.memo),int(A),int(B))
    print("PASS: exact rational oracle, no continuum PDE was solved.")
if __name__=="__main__":
    main()
