from fractions import Fraction as Q
def inner(f,g):
    return sum(c*d*Q(2,i+j+2) for i,c in f.items() for j,d in g.items())

t1={1:1}
t3={3:1}
u={0:2,2:-2}
ux={0:-4,2:8}
V={0:-Q(1,48),2:Q(1,12),4:-Q(1,16)}
Vr={1:Q(1,6),3:-Q(1,4)}
assert inner(u,{0:1})==1
assert inner(V,{0:1})==sum(V.values())==0
assert inner({1:-4},{1:-4})==8
assert inner(ux,ux)==Q(16,3)
assert 256*inner(Vr,Vr)==Q(4,9)
X2, XY, Y2 = 4*inner(t1,t1), -8*inner(t1,t3), 4*inner(t3,t3)-Q(4,9)
assert (X2,XY,Y2)==(2,-Q(8,3),Q(5,9))
A2,AB,B2=X2+XY+Y2,-6*X2-8*XY-10*Y2,9*X2+15*XY+25*Y2
assert A2==-Q(1,9) and AB+B2==-Q(39,9)
l=[Q(i,36) for i in (2,8,8)];m=[Q(i,36) for i in (3,3,12)]
assert sum(l)==sum(m)==Q(1,2)
assert sum(1/t for t in l)==sum(1/t for t in m)==27
assert sum(1/t**3 for t in l)-sum(1/t**3 for t in m)==Q(10125,4)
assert -m[0]**-2+m[2]**-2!=0 and -Q(1,6)**-2+Q(1,3)**-2!=0
print('disk: unit flux, axial energy 8, quadratic coefficient 32/3')
print('quartic: A^2=-1/9, AB+B^2=-39/9 after periodic integration')
print('geometry: type-I duration 1/2, inverse sum 27, inverse-cube difference 10125/4')
print('geometry: both inverse-length control derivatives nonzero')
# Angular average (component w_1/r)^2 is 1/2.
assert Q(1,2)*inner(t1,t1)==Q(1,4)
assert Q(1,2)*inner({1:1,3:-1},t1)==Q(1,12)
assert Q(4,3)-18*Q(1,12)==-Q(1,6)
assert Q(-1,6)*4*(2**2-1**2)==-2
print('moving disk: equal speed, curvature correction -1/6, n=2 vs n=1 exact difference prefactor -2')
print('PASS exact arithmetic; analytic proof and physical validation not replaced')
