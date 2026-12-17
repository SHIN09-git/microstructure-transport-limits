#!/usr/bin/env python3
"""Exact rank-one network controls for a single narrow contact."""
import sympy as s
from fractions import Fraction as F
from itertools import combinations
from minimal_carriers import EDGES,CHI,W
from joint_crossover_check import tensor

if not __debug__:raise SystemExit("Use assertions.")
Y=s.Matrix([[1,1,0],[-1,0,1],[0,-1,-1],[1,0,0],[0,1,0],[0,0,1]])
C=s.Matrix(W)
ELL=(1,2,2,1,1,2)
Q=s.eye(3)*s.Rational(4,5)+s.ones(3)*s.Rational(2,5)

def main():
    E=s.zeros(4,6)
    for j,(a,b) in enumerate(EDGES):
        E[a,j]=-1;E[b,j]=1
    assert E*Y==s.zeros(4,3)
    M=Y.T*s.diag(*ELL)*Y
    assert 4*C.T*M.inv()*C==Q
    u=s.symbols('u',positive=True)
    print("path, weak direction (not normalized), weak coefficient divided by w_defect/L")
    for j,(a,b) in enumerate(EDGES):
        z=Y[j,:].T
        N=(M+u*z*z.T)
        A=(4*C.T*N.inv()*C).applyfunc(s.factor)
        v=C.inv()*z
        p=M.inv()*z
        got=(Q-4*u/(1+u*(z.T*p)[0])*(C.T*p)*(C.T*p).T).applyfunc(s.factor)
        assert (A-got).applyfunc(s.factor)==s.zeros(3)
        A0=A.applyfunc(lambda x:s.limit(x,u,s.oo))
        assert A0*v==s.zeros(3,1) and A0.rank()==2
        q=s.simplify((v.T*A*v)[0]/v.dot(v))
        assert s.limit(u*q,u,s.oo)==4/v.dot(v)
        print(f"{a}{b}",list(v),1/v.dot(v))
        if j==3:
            b=s.Matrix([1,0,-1]);P=b*b.T/2
            assert (A-(Q-(s.Rational(4,5)-2/(u+s.Rational(5,2)))*P)).applyfunc(s.factor)==s.zeros(3)
    for L in (16,64,256,1024):
        r=F(L,4)
        a=1; b=L**2
        R=[r*x for x in ELL];R[3]+=b-a
        E=[(i,j,W[CHI.index(k)] if k in CHI else (0,0,0),1/R[k])
           for k,(i,j) in enumerate(EDGES)]
        A=s.Matrix(tensor(E,L))
        P=s.Matrix([[1,0,-1],[0,0,0],[-1,0,1]])/2
        R=1+F(8*(b-a),5*L)
        assert A==Q-(s.Rational(4,5)*(1-1/R))*P
        print("L",L,"exact one-chord weak graph ratio",R)
    print("PASS: six exact weak directions and one-link rank-one resistance updates.")
if __name__=="__main__":main()
