from fractions import Fraction as F
from itertools import product
# Piecewise-linear integer lists: area and inverse-square integral exact.
cands=[]
for middle in product(range(1,4),repeat=3):
    seq=(1,*middle,2)
    if max(abs(a-b) for a,b in zip(seq,seq[1:]))>1:
        continue
    if sum(F(a+b,2) for a,b in zip(seq,seq[1:]))!=F(15,2):
        continue
    cands.append((sum(F(1,a*b) for a,b in zip(seq,seq[1:])),seq))
assert min(cands)==(F(5,4),(1,2,2,2,2))
assert max(cands)==(F(11,6),(1,1,2,3,2))
print("toy extrema",min(cands),max(cands))
# The exact half-gap of the endpoint-offset construction.
R,T=F(".49239"),F(".00761")
r,w,b,p=map(F,[".00013",".0028",".00989","1.127"])
S=F(6);l1=(b-r)/S;l2=(b-w)/S
M=w*T-(w-r)**2/(2*p)
A=M-r*T;Bm=A+(w-r)**2/(2*S)
u=b-r; v=w-r
assert u*u<=S*Bm
pause=Bm/u-u/S; bottom=T+v/S-Bm/u-u/S
assert pause>0 and bottom>0
h=(b*T-M-((b-r)*l1+(b-w)*l2)/2)/(b-r)
assert h==bottom
x=(M-(w*w-r*r)/(2*S))/(T+(r-w)/S)
assert r<x<w
Rmin=(1/r-1/w)/S+(T-(w-r)/S)/x**2
Rmax=h/r**2+(1/r-1/b+1/w-1/b)/S+pause/b**2
assert Rmax/Rmin>50
print("square throat certified extrema",float(Rmin),float(Rmax),"ratio",float(Rmax/Rmin))
