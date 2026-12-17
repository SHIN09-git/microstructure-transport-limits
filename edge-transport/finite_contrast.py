#!/usr/bin/env python3
"""Certified upper energy of a rational gap trial; no finite-element solve.

All enclosures use exact rational box arithmetic. The proof of admissibility
and the slice dual lower bound are in finite-contrast.md, not in this script.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from itertools import product
if not __debug__: raise SystemExit("Keep assertions enabled.")
PILO,PIHI=F(157,50),F(22,7)
K=F(1,8)
R2=F(1,16)
M=1<<22

def ceil(x): return -((-x.numerator)//x.denominator)

def term3(rhi,lo,hi,z):
    d=lo[0]*lo[1]+lo[0]*lo[2]+lo[1]*lo[2]
    assert d>0
    a=2*rhi*min(F(1),hi[1]*hi[2]/d)
    b=z[0]**2*hi[1]*hi[2]*(hi[1]+hi[2])/(d*d)
    c=z[0]*z[1]*hi[0]*hi[2]**2/(d*d)
    f=z[0]*z[2]*hi[0]*hi[1]**2/(d*d)
    return (a+b)**2+c*c+f*f

def term2(rhi,lo,hi,z):
    d=sum(lo)
    assert d>0
    a=2*rhi*min(F(1),hi[1]/d)
    b=z[0]**2*hi[1]/(d*d)
    c=z[0]*z[1]*hi[0]/(d*d)
    return (a+b)**2+c*c

def exterior(n,Nr,Na):
    assert Nr>=16 and Na>=16
    scale=F(1,2*Nr)*F(1,Na)**(n-1)
    byaxis=[]
    for m in range(n if n==2 else 2):
        subtotal=0; cnt=0
        for ir in range(Nr):
            rl,rh=F(ir,2*Nr),F(ir+1,2*Nr)
            # Each tuple has lower p, upper p, upper (1-2r*a), upper a.
            allb=[]
            for i in range(Na):
                l,h=F(i,Na),F(i+1,Na)
                allb.append((l*(1-rh*l), h*(1-rl*h), 1-2*rl*l,h))
            constant=(1-rh,1-rl,1-2*rl,F(1))
            for row in product(allb,repeat=n-1):
                # Skip boxes certainly contained inside a removed tube/circle.
                if n==2:
                    if rh**2*(1+row[0][3]**2)<R2**2: continue
                    assert rl>0
                elif row[0][3]**2+row[1][3]**2 < K**2: continue
                seq=row[:m]+(constant,)+row[m:]
                lo,hi,z,_=zip(*seq)
                y=term2(rh,lo,hi,z)/rl if n==2 else term3(rh,lo,hi,z)
                subtotal+=ceil(M*y)
                cnt+=1
        byaxis.append((subtotal,cnt))
    if n==3:
        byaxis.append(byaxis[-1])  # same normalized integrand after swapping y,z
    return sum(t[0] for t in byaxis)*scale*(2**n)/M,[t[1] for t in byaxis]

def exp_partial_gt(x,N,threshold):
    term=total=F(1)
    for j in range(1,N+1):
        term*=x/j
        total+=term
    return total>threshold

def log2_lower():
    # log 2=2*atanh(1/3) and all terms are positive.
    return 2*(F(1,3)+F(1,81))

def implied(I2,I3,c,T,lo,hi,hmax):
    eta=F(1,c)
    assert F(0)<lo<=hi<=1 and F(0)<hmax<=F(1,16)
    assert exp_partial_gt(T,60,1/lo)
    assert exp_partial_gt(F(7,10),16,2)
    assert F(7,5)**2<2 and F(5,3)**2<3
    rho3=K*K*hi*hi/16  # dropping the volume restored in the short slab
    # Average slice log offset <0.73, using log(8)>2; gain length 55/64.
    # A positive atanh tail certifies log(8)>2.
    assert F(2)<3*log2_lower()
    assert (F(7,16)-F(1,8))/F(55,128)<F(73,100)
    assert rho3<F(1,128)**3 and hmax<F(1,128)
    E2=F(5,8)*(I2+F(28,10)/ (PILO/2))+F(5,2)*(F(3,2)*(PIHI/2)/4)
    BW2=eta*(E2+4*(T+F(73,100))/PILO+F(6,5))
    KA=F(55,64)*eta/BW2
    axial=1+K*K*hi*hi
    # Young a=1/4, one half of the volume is nominal low phase.
    E3rad=8*F(7,10)/(PILO/2)
    E3blend=F(3,2)*(PIHI/2)*(1+4*K*K)*(4*F(1,10)**2+8*F(2,5)**2)
    exterior_cost=F(5,8)*(I3+E3rad)+F(5,2)*E3blend
    gap_tube=2*eta*(4*T/PILO+F(6,5)*axial)
    flip_tube=4*hmax*F(6,5)*axial
    flip_bulge=240*PIHI*K*K*hi*hi/8
    KB=eta*exterior_cost+gap_tube+flip_tube+flip_bulge
    return KA,KB

def main():
    p=ArgumentParser(description=__doc__)
    p.add_argument("--grid",type=int,default=96)
    p.add_argument("--radial",type=int,default=48)
    a=p.parse_args()
    I2,C2=exterior(2,max(64,a.radial),max(64,a.grid))
    I3,C3=exterior(3,a.radial,a.grid)
    print("I2 <=",I2,"decimal", float(I2),"included boxes",C2)
    print("I3 <=",I3,"decimal", float(I3),"included boxes",C3)
    targets=(1000,10000,100000,1000000)
    for title in ("vanishing-budget nominal", "fixed-geometry tolerance"):
        print(title)
        for c,ln,lb in zip(targets,("7","37/4","231/20","277/20"),("1.04","8.04","63.36","511.8")):
            if title=="vanishing-budget nominal":
                eta=F(1,c)
                KA,KB=implied(I2,I3,c,F(ln),eta,eta,eta*eta)
            else:
                low,high,hmax=F(1,125),F(1,80),F(1,10000)
                assert 8*PIHI*K*K*high*high/2<F(1,10000)
                KA,KB=implied(I2,I3,c,F(97,20),low,high,hmax)
                lb={1000:"1.37",10000:"11.82",100000:"48.81",1000000:"71.02"}[c]
            if a.grid>=96 and a.radial>=48:
                assert KA/KB>F(lb)
            print(f"c={c:>7} A lower {float(KA):.10g}; B upper {float(KB):.10g}; certified ratio lower {float(KA/KB):.10g}")
            print(" ",KA,KB)
    print("PASS: finite rational certificate inequalities, not numerical PDE solutions.")

if __name__=="__main__": main()
