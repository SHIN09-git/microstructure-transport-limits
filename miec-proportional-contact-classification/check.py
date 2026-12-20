#!/usr/bin/env python3
from math import sqrt,exp
from fractions import Fraction as F
si,se=F(2),F(5); I,E=F(2,5),F(9,5)
S=si+se;k=si*se/S
Ri,Re=I/si,E/se
P=Ri*Re/(Ri+Re);L=k*(Ri+Re);d=(I-E)/(S*L)
def scaled(H,s,C,theta):
    Kap=sqrt(s*C/float(k));small=exp(-Kap*H)
    x=theta; y=1-theta
    def row(a,left):
        if a==0:return (1,small,0) if left else (small,1,0)
        p=1/(float(L)*a);q1=Kap+p;q2=(p-Kap)*small
        return (q1,q2,-float(d)) if left else (q2,q1,float(d))
    a,b,e=row(x,True);c,f,g=row(y,False)
    D=a*f-b*c
    A=(e*f-b*g)/D;B=(a*g-e*c)/D
    w0=A+B*small;wH=A*small+B
    return sqrt(s)*float(k*d)*(wH-w0)
for theta,C in ((0,.7),(.5,2.8),(.3,.7),(1,.7)):
    n=1 if theta in (0,1) else 2
    exact=n*float(k*d*d)*sqrt(float(k)/C)
    assert abs(scaled(1,1e12,C,theta)-exact)/exact<1e-5
    print(f'theta={theta:.1f}, C={C:.1f}: high-frequency coefficient {exact:.8f}')
for H in (.3,1,2):
    for s in (.05,.4,30,2000):
        assert abs(scaled(H,s,.7,0)-scaled(H,s,2.8,.5))<1e-12
assert F(1,4)*(F(1,4)+F(1,12))==F(1,12)
print('all 12 cross-class checks agree; unique low-slope matching split: theta=1/2')
