#!/usr/bin/env python3
"""Scalar impedance diagnostics and finite combinatorial face-pool checks."""
from collections import Counter
from itertools import product
import mpmath as mp
from minimal_carriers import FACE
from vanishing_excess_check import fixture
from joint_crossover_check import add,neg,assemble

mp.mp.dps=60

def weights(eta,T,bridge):
    ep=mp.sqrt(eta)
    p=4*ep/(mp.pi*mp.sqrt(1+eta/3))
    t=mp.tanh(p*T)
    b=mp.mpf(1) if bridge else eta
    mu=[ep/mp.sqrt(1+eta/3),ep*mp.sqrt(1+eta/3)]
    beta=[b*mp.sqrt(3)/2,b*2/mp.sqrt(3)]
    a=[m*(q+m*t)/(m+q*t) for m,q in zip(mu,beta)]
    z=mp.tanh(4*ep*T/mp.pi)
    q=ep/z if bridge else ep*z
    assert a[0]<=a[1]
    assert max(abs(u/q-1) for u in a)<10*(ep+1/T)
    return a[0],a[1],q

def link(q,d,L):
    r=tuple((a+b)%L for a,b in zip(q,d))
    if next(a for a in d if a)>0:return q,r,d
    return r,q,neg(d)

def face_pool(m):
    L,Q,H,O=fixture(m);S=H|O;links,_=assemble(L,S)
    used=Counter();virtual=0
    for route in Q:
        for u,v in zip(route,route[1:]):
            h=tuple(x%L for x in u)
            d=tuple(y-x for x,y in zip(u,v))
            assert link(h,d,L) in links
            if d in FACE:
                used[link(h,d,L)]+=1
                continue
            legs=[tuple(d[k] if k==j else 0 for k in range(3))
                  for j in range(3) if d[j]]
            assert len(legs)==2
            for l,r in (legs,legs[::-1]):
                p=tuple((a+b)%L for a,b in zip(h,l))
                if p not in S:continue
                a=link(h,l,L);b=link(p,r,L)
                assert a in links and b in links
                used[a]+=2;used[b]+=2;virtual+=1
                break
    mx=max(used.values(),default=0)
    assert mx<=17
    return virtual,mx

def main():
    print("L gap-critical w/(eta*L2) bridge-critical w/(eta*L2) sharp w/sqrteta")
    for n in (16,64,256,1024,4096):
        L=mp.mpf(n)
        a,b,w=weights(L**(-6),L**2,False)
        a,b,v=weights(L**(-3),L,True)
        a,b,u=weights(L**(-4),L**3,False)
        print(n,mp.nstr(w*L**4,12),mp.nstr(v*L,12),mp.nstr(u*L**2,12))
    print("L virtual_diagonals maximum_face_charge")
    for m in (16,32,64,128,256):
        v,c=face_pool(m)
        print(4*m,v,c)
    print("PASS: diagnostic scalar impedances; exact bounded face charging on the checked cells.")
    print("The scalar table is not a certified finite-cell continuum comparison.")
if __name__=="__main__":
    main()
