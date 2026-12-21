"""Exact finite evidence for matched-deck square-corner Bloch examples; Python stdlib."""
from fractions import Fraction as F
from itertools import product

K=list(product(range(2), repeat=2))
u=[(0,0),(3,1),(2,0)]
v=[(0,0),(2,1),(2,2)]
S=[{((a+sg*c)%4,(b+sg*d)%4) for a,b in u for c,d in v} for sg in (1,-1)]
assert list(map(len,S))==[9,9]
G=list(product(range(4),repeat=2))
def diffsets(T):
    return [sum(((x+a)%4,(y+b)%4) in T for x,y in T) for a,b in G]
assert diffsets(S[0])==diffsets(S[1])
# Every distinct triangle at a four-mode square has weighted factor q^4.
def f4(T,a,b):
    return sum((1j)**((a*x+b*y)%4) for x,y in T)
def ent(T,a,b):
    return f4(T,a[0]-b[0],a[1]-b[1]) if a!=b else 0
tri=[sum(ent(T,a,b)*ent(T,b,c)*ent(T,c,a) for a,b,c in product(K,repeat=3)) for T in S]
assert tri==[-72,120]
# Coefficients indexed by (degree in t, degree in q). Gaussian integers
# here are represented exactly by complex; all intermediates are small integers.
def pmul(A,B):
    C={}
    for (i,j),a in A.items():
        for (k,l),b in B.items():
            key=(i+k,j+l)
            C[key]=C.get(key,0)+a*b
    return {k:z for k,z in C.items() if z}
from itertools import permutations
for n,T in enumerate(S):
    M=[[{(1,0):1} if a==b else
        {(0,sum(abs(i-j) for i,j in zip(a,b))):-ent(T,a,b)}
        for b in K] for a in K]
    det={}
    for p in permutations(range(4)):
        term={(0,0):(-1)**sum(p[i]>p[j] for i in range(4) for j in range(i+1,4))}
        for i,j in enumerate(p):term=pmul(term,M[i][j])
        for k,z in term.items():det[k]=det.get(k,0)+z
    terms=[]
    for s in (1,-1):
        terms.append({(2,0):1,(1,1):2*s*(1 if n==0 else -1),
                      (0,2):-4,(0,4):-5,(0,3):-s*(6 if n==0 else 10)})
    assert {k:z for k,z in det.items() if z}==pmul(*terms)
print("two-deck: exact difference table, two factored characteristic polynomials, and centered cubic traces -72 q^4, +120 q^4")

def atan_bounds(den,j):
    a=sum((-1)**i*F(1,(2*i+1)*den**(2*i+1)) for i in range(j))
    b=a+(-1)**j*F(1,(2*j+1)*den**(2*j+1))
    return min(a,b),max(a,b)
l,h=atan_bounds(5,15)
a,b=atan_bounds(239,5)
lo,hi=(16*l-4*b)/8,(16*h-4*a)/8
q0=1-hi**2/6+lo**4/120-hi**6/5040
q1=1-lo**2/6+hi**4/120-lo**6/5040+hi**8/362880
q,Q=F(97449,100000),F(97450,100000)
assert q<q0<q1<Q
# Positive roots r_+ and r_- of (t +/- q)^2 = 5 q^4 +/- j q^3 + 5 q^2.
# Signs are selected by s; positive root is -s*q + sqrt(...).
def signpoly(t,j,s):
    lo=(t+(q if s==1 else -Q))**2-5*Q**4-5*Q**2
    hi=(t+(Q if s==1 else -q))**2-5*q**4-5*q**2
    return (lo-j*Q**3,hi-j*q**3) if s==1 else (lo+j*q**3,hi+j*Q**3)
def bound(l,r,j,s):
    assert l+(q if s==1 else -Q)>0
    assert signpoly(l,j,s)[1]<0<signpoly(r,j,s)[0]
bound(F(2873,1000),F(2875,1000),6,1)
bound(F(2898,1000),F(2901,1000),6,-1)
# B uses j=10 and sign of Q in root reversed; direct formula.
assert (5-Q)**2-5*q**4-5*q**2-10*q**3<0
# The potentially positive root of its other factor is also negative:
# t=-q+sqrt(5q^4-10q^3+5q^2), and the sqrt < q.
assert 5*Q**4-10*q**3+5*Q**2 < q*q
# \mu_j / (1/lambda0) error <= eta^2/(4/5-2eta).
# At eta <=1e-5, A normalized inverse-eigenvalue gap is < eta*0.000464;
# B gap > eta*0.078, hence squared-frequency gap ratio >160.
eta=F(1,100000)
E=2*eta/(F(4,5)-2*eta)
aa=F(28,1000)/64+E
bb=F(5,64)-E
assert F(23,1000)/64>E
assert bb/(aa*(1+eta)**2)>160
print("two-deck: first local squared-frequency gap ratio >160 for 0 < eta <= 1e-5")

A=(1,1,-1)
B=(1,1,1,1,-1,1,1)
def seq(b):
    w=[x*y for y in b for x in A]
    return [i for i,x in enumerate(w+[-x for x in w]) if x==1]
U,V=[seq(b) for b in (B,B[::-1])]
def deck(T,k):
    t=set(T)
    return tuple(sum(all((x+d)%42 in t for d in a) for x in t)
                 for a in product(range(42),repeat=k-1))
assert deck(U,3)==deck(V,3)
# Work in Z[x]/Phi_42(x), Phi_42 = x^12+x^11-x^9-x^8+x^6-x^4-x^3+x+1.
phi=(1,1,0,-1,-1,0,1,0,-1,-1,0,1,1)
def rem(a):
    a=list(a)+[0]*max(0,12-len(a))
    for j in range(len(a)-1,11,-1):
        z=a[j]
        for i,p in enumerate(phi):a[j-12+i]-=z*p
    return a[:12]
def mul(a,b):
    c=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):c[i+j]+=x*y
    return rem(c)
def z(T,k):
    a=[0]*42
    for j in T:a[(j*k)%42]+=1
    return rem(a)
def bprod(T,k):
    a=z(T,k)
    return mul(mul(mul(a,a),a),z(T,-3*k))
P=[bprod(U,1),bprod(U,-1),bprod(V,1),bprod(V,-1)]
d=[F(a+b-c-e,2) for a,b,c,e in zip(*P)]
assert d==[144,720,-288,-720,-288,576,1152,-432,-1584,-144,720,432]
print("three-deck: all 42^2 exact oriented counts match, four-cycle cyclotomic remainder nonzero")
