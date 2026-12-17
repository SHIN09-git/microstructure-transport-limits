#!/usr/bin/env python3
"""Exact geometry controls for same-topology bridge pairs."""
from fractions import Fraction as F
from itertools import combinations
import mpmath as mp
from vanishing_excess_check import paths
from minimal_carriers import FACE
from joint_crossover_check import assemble
from rounded_crossover_check import weights

if not __debug__:raise SystemExit("Use assertions.")

def radial(x,a,b):
    return x*b/a if x<=a else b+(1-b)*(x-a)/(1-a)

def check_radial():
    for a,b in [(F(1,8),F(1,32)),(F(1,16),F(3,8))]:
        assert radial(0,a,b)==0 and radial(a,a,b)==b and radial(1,a,b)==1
        X=[F(k,128) for k in range(129)]
        Y=[radial(x,a,b) for x in X]
        assert all(u<v for u,v in zip(Y,Y[1:]))
        assert [radial(y,b,a) for y in Y]==X
    print("two positive core radii: exact piecewise-linear radial inverse")

def fixture(m):
    L=4*m
    H={tuple(a%L for a in p) for Q in paths(m) for p in Q}
    links,E=assemble(L,H)
    assert not any(d in FACE for a,b,d in links)
    assert len(H)==9*m-2 and len(links)==9*m
    avoid=set(H)
    for p,q,d in links:
        for i in range(3):
            if d[i]:
                x=list(p);x[i]=(x[i]+d[i])%L;x=tuple(x)
                assert x not in H
                avoid.add(x)
    proj={(i,j):{(p[i],p[j]) for p in avoid} for i,j in combinations(range(3),2)}
    assert 3*len(avoid)<L**2
    low=next((x,y,z) for x in range(L) for y in range(L)
             if (x,y) not in proj[0,1] for z in range(L)
             if (x,z) not in proj[0,2] and (y,z) not in proj[1,2])
    for i in range(3):
        for k in range(L):
            p=list(low);p[i]=k
            assert tuple(p) not in avoid
    return L,len(H),len(links),len(avoid),low

def main():
    check_radial()
    print("L occupied alternating_links buffer_voxels common_low_line_intersection")
    for m in (8,16,32,64,128,256):
        L,n,M,B,p=fixture(m)
        kappa=F(1,8)
        for lam in (F(1,8),F(1,32)):
            gain_over_pi=M*kappa*kappa*lam*lam/24
            r3=M*kappa*kappa*lam*lam/(32*n)
            assert F(4,3)*n*r3==gain_over_pi and r3<F(1,16)**3
        delta_=kappa*kappa*M/(12*L**3)
        assert delta_==3*kappa*kappa/(16*L**2)
        print(L,n,M,B,p)
    print("exact normalized D_k coefficient before k*(lambda_A^2-lambda_B^2): 3*pi/(1024*L^2)")
    print("L diagnostic w_A/w_B divided by L/log(L) for eta=L^-6, T_A=log(L), T_B=L")
    for n in (16,64,256,1024,4096):
        L=mp.mpf(n)
        a=weights(L**(-6),mp.log(L),True)[2]
        b=weights(L**(-6),L,True)[2]
        print(n,mp.nstr(a/b*mp.log(L)/L,12))
    print("PASS: exact buffer lines, volume budget and radial maps. Ratios are scalar diagnostics only.")

if __name__=="__main__":
    main()
