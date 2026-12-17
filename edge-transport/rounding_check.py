#!/usr/bin/env python3
"""Exact local identity checks and decimal crossover controls.

This is a check of the radial formulas, not a continuum solver.
All assertions in exact() compare rational numbers. The decimal table
checks limiting trends; it is not an enclosure of any finite specimen.
"""
from decimal import Decimal as D, localcontext
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Retain assertions.")

def robin(mu,b,q):
    """First-ray admittance; q=exp(pT)>0, q>=1."""
    f=(q*q-1)/(q*q+1)
    return mu*(b+mu*f)/(mu+b*f)

def independent_integral(A,p,b,q):
    """Solve in two exponentials, then integrate the energy explicitly."""
    mu=A*p
    # v(t)=a*exp(-pt)+c*exp(pt); a+c=1 and
    # -(mu-b)*a/q+(mu+b)*c*q=0.
    r=(mu-b)/((mu+b)*q*q)
    a=1/(1+r)
    c=r*a
    val=a/q+c*q
    assert -mu*a/q+mu*c*q+b*val==0
    return mu*(a*a*(1-1/(q*q))+c*c*(q*q-1))+b*val*val

def exact():
    count=0
    for A,p,b,q in product(map(F,("1/2","3","11/10")),map(F,("1/200","1","23/7")),
                             map(F,("0","1/103","1/2","13","500")),
                             map(F,("1","7/6","2","19/2","10","10000"))):
        mu=A*p
        a=robin(mu,b,q)
        assert a==independent_integral(A,p,b,q)
        assert min(mu,b)<=a<=max(mu,b)
        for r in map(F,("1","5/3","100")):
            assert robin(mu,b,q*r)==robin(mu,robin(mu,b,q),r)
            assert robin(mu,b,q*r)==robin(mu,robin(mu,b,r),q)
        # With A,B,b all scaled by h>0, p and q stay fixed.
        assert robin(4*mu/3,4*b/3,q)==4*a/3
        if b>0:
            # Cauchy trace lower, using only the radial derivative and disk.
            # For T=log(q)/p, log(q)<=q-1.
            assert a>=1/((q-1)/mu+1/b)
        # b=mu means that terminating an annulus with its own infinite-ray
        # admittance leaves the whole impedance unchanged.
        assert robin(mu,mu,q)==mu
        count+=1
    print(count,"exact annulus/terminal-energy comparisons passed")

def numerical():
    with localcontext() as c:
        c.prec=90
        pi=D("3.141592653589793238462643383279502884197169399375105820974944592307816406286")
        s=pi/2
        def alpha(eta,T,b):
            p=2*eta.sqrt()/(s*(1+eta/3).sqrt())
            mu=eta.sqrt()/(1+eta/3).sqrt()
            q=(-2*p*T).exp()
            f=(1-q)/(1+q)
            return mu*(b+mu*f)/(mu+b*f)
        roots=[]
        for n in (3,6,12,24,40):
            eta=D(10)**(-n)
            T=-(eta.ln()) # lambda=eta
            gap=alpha(eta,T,eta*D(3).sqrt()/2)
            bridge=alpha(eta,T,D(3).sqrt()/2)
            g=gap/((4/pi)*eta*T)
            b=bridge/((pi/4)/T)
            rat=(bridge/gap)/((pi*pi/16)/(eta*T*T))
            roots.append((abs(g-1),abs(b-1),abs(rat-1)))
            print(f"eta=1e-{n:<2} lambda=eta: local gap/limit {g:.9f}, bridge/limit {b:.9f}, ratio/limit {rat:.9f}")
        assert all(all(y<x for x,y in zip(before,after))
                   for before,after in zip(roots,roots[1:]))
        assert max(roots[-1]) < D("0.02")
        for n in (4,8,12,16):
            eta=D(10)**(-n)
            w=(D(1),D(2),D(5))
            gap=[]
            bridge=[]
            for t in w:
                T=t*pi/(4*eta.sqrt())
                gap.append(alpha(eta,T,eta*D(3).sqrt()/2)/eta.sqrt())
                bridge.append(alpha(eta,T,D(3).sqrt()/2)/eta.sqrt())
            # In the critical regime the normalized limiting products are 1.
            prod_err=max(abs(x*y-1) for x,y in zip(gap,bridge))
            assert D("1e-50") < prod_err < eta.sqrt()/5
            for t,gg,bb in zip(w,gap,bridge):
                tanh=(1-(-2*t).exp())/(1+(-2*t).exp())
                assert abs(gg/tanh-1) < 2*eta.sqrt()
                assert abs(bb*tanh-1) < 2*eta.sqrt()
            print(f"eta=1e-{n:<2} critical local gap/eps:",", ".join(f"{v:.7f}" for v in gap))
    print("PASS: local arithmetic and limiting controls; not finite-cell conductivities.")

if __name__=="__main__":
    exact()
    numerical()
