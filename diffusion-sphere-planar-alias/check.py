from fractions import Fraction as Q
from math import comb
from cmath import tanh

# Normalized A=L=D=1; exact physical coefficients.
n=8
assert sum(Q(1,2**j) for j in range(1,n+1))+Q(1,2**n)==1
assert sum(Q(1,4**j) for j in range(1,n+1))+Q(1,3*4**n)==Q(1,3)
slab_cube_integral=sum(Q((-1)**j*comb(3,j),2*j+1) for j in range(4))
sphere_cube_integral=sum(Q((-1)**j*comb(3,j),2*j+3) for j in range(4))
sphere=sphere_cube_integral/6**3
slab_all=slab_cube_integral/(2**3*(2**8-1))
assert sphere==Q(2,8505) and slab_all==Q(2,8925)
assert 2*(sphere-slab_all)==Q(16,722925)
assert Q(1,7)-Q(1,9)==Q(2,63)

def S(x):
    if abs(x)<0.02:
        return x*x/3 - x**4/45 + 2*x**6/945-x**8/4725 + 2*x**10/93555
    return x/tanh(x)-1
def P(x):
    return x*tanh(x)
for x in (0.02,0.5,4,20,0.003+0.003j,0.5+0.5j,3+3j,20+20j):
    for J in range(1,9):
        val=sum(P(x/2**j) for j in range(1,J+1))+S(x/2**J)
        assert abs(val-S(x))<3e-13*max(1,abs(S(x)))
print('dyadic exact finite mixed tail: numerical references passed for eight real/passive complex points')
print('active area 1, active volume 1/3; kinetic leading separation 2r/63')
print('torsion cube integrals sphere 2/8505, dyadic planes 2/8925')
print('second-harmonic coefficient difference at η=A=L=D=1: 16/722925')
print('PASS author-side arithmetic and kernel replay; no physical validation')
