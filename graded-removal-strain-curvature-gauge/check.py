from fractions import Fraction as F
from math import comb
def prod(a,b):
    c=[F(0)]*(len(a)+len(b)-1)
    for i,v in enumerate(a):
        for j,w in enumerate(b): c[i+j]+=v*w
    return c
def powp(x,n):
    a=[F(1)]
    for _ in range(n): a=prod(a,x)
    return a
def ev(p,x): return sum(w*x**i for i,w in enumerate(p))
def integ(p,l,r,k=0): return sum(w*(r**(i+k+1)-l**(i+k+1))/F(i+k+1) for i,w in enumerate(p))
l=F(1,8); r=F(3,8)
p=prod(powp([-l,F(1)],5),powp([r,F(-1)],5))
for _ in range(3): p=[i*p[i] for i in range(1,len(p))]
assert [integ(p,l,r,k) for k in range(3)]==[0,0,0]
assert ev(p,F(3,16))!=0 and F(1000,4**7)<1
base=prod(powp([F(-1,2),F(1)],2),powp([F(1),F(-1)],2))
assert -integ(base,F(1,2),F(1))/3==-F(1,2880)
print("exact traditional stiffness moments unchanged, nonzero local modulus difference",ev(p,F(3,16)))
print("inactive release strain -1/2880 with distinct local residual stresses")
print("PASS")
