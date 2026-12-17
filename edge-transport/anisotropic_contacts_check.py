#!/usr/bin/env python3
"""Exact in-plane angular integrals and affine anisotropic 3D graph."""
import sympy as s
from itertools import product
if not __debug__:raise SystemExit("Use assertions.")

def integrals():
    a,b=s.symbols('a b',positive=True)
    c=s.symbols('c',real=True)
    d=s.symbols('d',positive=True)
    u=s.symbols('u',real=True)
    # d^2=a*b-c^2; write b=(d^2+c^2)/a for exact simplification.
    H=s.atan((a*u-c)/d)/d
    B=(d*d+c*c)/a
    assert s.simplify(s.diff(H,u)-1/(a*u*u-2*c*u+B))==0
    z=s.limit(H,u,s.oo)-H.subs(u,0)
    assert s.simplify(z-(s.pi/2+s.atan(c/d))/d)==0
    ep=s.pi/(2*s.sqrt(a*b))
    assert s.simplify(z.subs({c:0,d:s.sqrt(a*b)})-ep)==0
    print("quadrant reciprocal angular integral",z,"with d=sqrt(det transverse A)")

def edge(A,B,t,sign):
    i,j=[k for k in range(3) if k!=t]
    a=A.extract([i,j],[i,j]);b=B.extract([i,j],[i,j])
    ah,bh=s.sqrt(a.det()),s.sqrt(b.det())
    m=ah*(s.pi/2+sign*s.atan(a[0,1]/ah))
    g=bh/(s.pi/2-sign*s.atan(b[0,1]/bh))
    return s.simplify(s.sqrt(m*g))

def symbolic_tensor(A,B):
    K=s.zeros(3)
    for t in range(3):
        i,j=[k for k in range(3) if k!=t]
        w,u=edge(A,B,t,1),edge(A,B,t,-1)
        K[i,i]+=(w+u)/2;K[j,j]+=(w+u)/2
        K[i,j]+=(w-u)/2;K[j,i]+=(w-u)/2
    return K

def graph(A,B,L):
    masks={x for x in product(range(L),repeat=3) if sum(x)%2==0}
    K=s.zeros(3);charge={p:s.zeros(3,1) for p in masks};links=0
    for d in product((-1,0,1),repeat=3):
        if sum(map(abs,d))!=2 or next(z for z in d if z)<0:continue
        t=d.index(0)
        w=edge(A,B,t,-1 if d.count(-1)%2 else 1)
        v=s.Matrix(d)
        for p in masks:
            q=tuple((x+y)%L for x,y in zip(p,d))
            assert q in masks
            K+=w*v*v.T/L**3
            charge[p]+=w*v;charge[q]-=w*v
            links+=1
    assert links==3*L**3
    assert all(x.applyfunc(s.simplify)==s.zeros(3,1) for x in charge.values())
    return K.applyfunc(s.simplify)

def main():
    integrals()
    a,b=s.symbols('a b',positive=True)
    assert symbolic_tensor(a*s.eye(3),b*s.eye(3))==2*s.sqrt(a*b)*s.eye(3)
    A=s.Matrix([[1,1,0],[1,2,0],[0,0,1]]);B=s.eye(3)
    assert A.is_positive_definite
    Q=symbolic_tensor(A,B).applyfunc(s.simplify)
    assert edge(A,B,2,1)==s.sqrt(6)/2 and edge(A,B,2,-1)==s.sqrt(2)/2
    assert s.simplify(Q[0,1]-(s.sqrt(6)-s.sqrt(2))/4)==0
    for L in (2,4):
        assert (graph(A,B,L)-Q).applyfunc(s.simplify)==s.zeros(3)
        print("fixed grid L",L,"lifted affine current balance and tensor exact")
    print("checkerboard rows",Q.tolist())
    # Axial cross terms do not change the local xy transverse block.
    A2=s.Matrix([[1,1,F(1,10)],[1,2,F(1,8)],[F(1,10),F(1,8),2]])
    assert A2.is_positive_definite and edge(A,B,2,1)==edge(A2,B,2,1)
    print("PASS: scalar restoration, angular integrals, transverse block and periodic graph.")
if __name__=="__main__":
    from fractions import Fraction as F
    main()
