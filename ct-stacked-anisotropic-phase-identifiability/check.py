from fractions import Fraction as F
from itertools import product
from random import Random
def mv(A,x):return [sum(a*b for a,b in zip(r,x)) for r in A]
def flat(A,B,e):
    x,z=e[:2],e[-1]
    r=[a[2][2] for a in (A,B)]
    g=[sum(a[2][i]*x[i] for i in range(2)) for a in (A,B)]
    j=(2*z+sum(b/a for a,b in zip(r,g)))/sum(1/a for a in r)
    E=[x+[(j-b)/a] for a,b in zip(r,g)]
    J=[mv(a,e) for a,e in zip((A,B),E)]
    assert J[0][2]==J[1][2]==j
    assert (E[0][2]+E[1][2])/2==z
    return E[0][2]-E[1][2],[J[0][i]-J[1][i] for i in range(2)]
M=lambda y:[[F(x) for x in r] for r in y]
A=M([[4,1,1],[1,3,0],[1,0,2]])
B=M([[3,0,0],[0,2,1],[0,1,3]])
nr,j=flat(A,B,list(map(F,(1,0,0))))
assert nr
wave=(j[1],-j[0]) if any(j) else (F(1),F(0))
assert sum(a*b for a,b in zip(wave,j))==0
A=M([[4,1,1],[1,3,0],[1,0,2]])
B=M([[3,0,1],[0,2,0],[1,0,2]])
nr,j=flat(A,B,list(map(F,(1,0,0))))
assert nr==0 and j[0]!=0
print('anisotropic flat transmission: both nonvanishing branches')

rng=Random(2713)
for _ in range(150):
    A,B=F(rng.randrange(1,20),7),F(rng.randrange(1,20),9)
    jump,wind=F(rng.randrange(-8,9),11),F(rng.randrange(-8,9),13)
    # Real and imaginary parts of x, y=x-jump (physical height cosine phase).
    xa=B*jump/(A+B);ya=xa-jump;xi=wind/(A+B)
    q=A*(xa**2+xi**2)+B*(ya**2+xi**2)-2*wind*xi
    assert q==(A*B*jump**2-wind**2)/(A+B)
    for dx,di in product((F(-1,7),F(0),F(2,5)),repeat=2):
        t=A*((xa+dx)**2+(xi+di)**2)+B*((ya+dx)**2+(xi+di)**2)-2*wind*(xi+di)
        assert t-q==(A+B)*(dx**2+di**2)
print('exact complex-mode minimizer sign and coefficients',150)
print('PASS')
