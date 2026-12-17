#!/usr/bin/env python3
"""Dense-sphere packing, volume restoration and shell-trial controls."""
from fractions import Fraction as F
from itertools import product
import mpmath as mp
import sympy as s
from equal_topology_check import fixture as sparse_fixture
from vanishing_excess_check import paths
from joint_crossover_check import assemble
from math import floor
if not __debug__:raise SystemExit("Use assertions.")
mp.mp.dps=40

def packing(L,d=4):
    H={tuple(x%L for x in p) for Q in paths(L//4) for p in Q}
    n=L//d; dropped=set()
    # Use a doubled-integer buffer of radius 10 around every
    # route site; this contains the intended radius-9 curve
    # buffer since each point of a unit diagonal is within
    # one length unit of a site.
    for p in H:
        q=[(2*a-d-1)//(2*d) for a in p]
        for j in product(*(range(x-3,x+4) for x in q)):
            ds=sum((2*d*b+d+1-2*a)**2 for a,b in zip(p,j))
            if ds<=400:dropped.add(tuple(x%n for x in j))
    S=n**3-len(dropped)
    vol_per_ball=F(L**3//2-len(H),S)
    assert vol_per_ball*S+len(H)==L**3//2
    rho=mp.root(3*mp.mpf(vol_per_ball.numerator)/(4*mp.pi*vol_per_ball.denominator),3)
    assert rho<d/2
    LNK,_=assemble(L,H)
    buf=set(H)
    for p,q,v in LNK:
        for i in range(3):
            if v[i]:
                z=list(p);z[i]=(z[i]+v[i])%L;buf.add(tuple(z))
    invalid={(i,j):{(p[i],p[j]) for p in buf}
             for i,j in ((0,1),(0,2),(1,2))}
    U=range(0,L,d)
    p=next((x,y,z) for x in U for y in U if (x,y) not in invalid[0,1]
           for z in U if (x,z) not in invalid[0,2] and (y,z) not in invalid[1,2])
    return len(H),len(dropped),rho,p

def shell():
    R,r=s.symbols('R r',positive=True)
    x=s.symbols('x',positive=True)
    g=(R**3/(R**3-r**3))*(x-r**3/x**2)
    assert g.subs(x,r)==0 and s.simplify(g.subs(x,R)-R)==0
    assert s.simplify(s.diff(g,x,2)+2*s.diff(g,x)/x-2*g/x**2)==0
    fraction=s.pi/6
    q=s.simplify(1-fraction+fraction*s.diff(g,x).subs(x,R)
                  .subs(r**3,3*R**3/s.pi))
    assert s.simplify(q-(1+s.Rational(3,2)/(1-3/s.pi)))==0
    print("unit background bracket: Hashin-Shtrikman lower 4; shell trial upper",
          s.N(q,15),"=",q)

def main():
    shell()
    print("L high_sites dropped_spheres adjusted_radius common_low_line")
    for L in (256,384,512,768,1024):
        n,k,r,p=packing(L)
        print(L,n,k,mp.nstr(r,12),p)
    print("PASS: exact half-volume budget and low-line buffers; no dense PDE solved.")
if __name__=="__main__":
    main()
