#!/usr/bin/env python3
"""Rational volume and discrete topology checks for the balanced construction."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import product
if not __debug__: raise SystemExit("Use assertions.")

def volume_checks():
    tests=0
    # All volume terms carry the same irrational factor pi, removed here.
    k=F(1,8)
    for a in (4,10,100,1000,1000000):
        eta=F(1,a)
        la=eta
        h=eta*eta
        V=k*k*la*la/12
        f=1-(1-2*h)**3
        Vs= k*k*la*la*F(2,3)*(F(1,8)-(F(1,2)-h)**3)
        assert Vs==V*f and 0<f<F(1,2)
        rr=k*k*la*la*(F(1,2)-f)/8
        assert 0<rr<F(1,8)**3
        Vbulge=F(2,3)*rr
        assert Vs+Vbulge==V/2
        assert 3*V+6*Vbulge==k*k*la*la*(1-2*h)**3/2
        tests+=1
    return tests

def verify_cut(L,phase,axis):
    H={v for v in product(range(L),repeat=3) if sum(v)%2==phase}
    centers={v for v in H if v[axis]==0}
    assert len(centers)==L*L//2
    steps=[tuple((1 if a==axis else sign if a==t else 0) for a in range(3))
           for t in range(3) if t!=axis for sign in (-1,1)]
    # Each edge object retains the oriented physical step in the lift.
    cross={(u,d) for u in H if u[axis]==L-1 for d in steps}
    assert len(cross)==2*L*L
    used=set()
    for a in centers:
        for d in steps:
            cycle=set()
            x=a
            for _ in range(L):
                step=(x,d)
                assert x in H and step not in cycle and step not in used
                cycle.add(step)
                x=tuple((v+j)%L for v,j in zip(x,d))
            assert x==a and len(cross&cycle)==1
            # By construction it traverses d L times, so winding vector d.
            used.update(cycle)
    assert len(used)==2*L**3 and len(used&cross)==len(cross)
    # Check that face-edge connections from different axial directions
    # link every site in the period cell, and allow primitive axial winding.
    data=defaultdict(set)
    for u in H:
        for d in product((-1,0,1),repeat=3):
            if sum(map(abs,d))!=2: continue
            v=tuple((x+j)%L for x,j in zip(u,d))
            assert v in H
            data[u].add(v)
    reached={next(iter(H))}; q=list(reached)
    while q:
        u=q.pop()
        unvisited=data[u]-reached
        reached.update(unvisited)
        q.extend(unvisited)
    assert reached==H
    for i in range(3):
        j=(i+1)%3
        a=tuple(int(k==i)+int(k==j) for k in range(3))
        b=tuple(int(k==i)-int(k==j) for k in range(3))
        walk=(a,b)*(L//2)
        net=tuple(sum(d[k] for d in walk) for k in range(3))
        assert net==tuple(L*int(k==i) for k in range(3))
    return len(cross)

def pair_checks():
    cases=0
    for L in (2,4,6):
        # Integer example only. The actual identity is marginal algebra,
        # requiring neither cubical pixels nor particular masks.
        from random import Random
        r=Random(31+L)
        xs=list(product(range(L),repeat=3))
        m=set(r.sample(xs,len(xs)//2))
        for h in xs:
            counts=Counter((x in m,tuple((x[j]+h[j])%L for j in range(3)) in m) for x in xs)
            assert all(counts[a,b]==counts[not a,not b] for a,b in product((False,True),repeat=2))
            cases+=1
    return cases

def main():
    print(volume_checks(),"exact volume budgets (coefficients of pi)")
    modes=set()
    for L,ph,ax in product((2,4,6,8),(0,1),range(3)):
        modes.add((L,verify_cut(L,ph,ax)))
    for L,q in sorted(modes): print(f"L={L}: matching coarse cut {q} in every phase and axis")
    print(pair_checks(),"finite displacement/complement regression checks")
    print("PASS: no continuum field or empirical uncertainty claim.")

if __name__=="__main__": main()
