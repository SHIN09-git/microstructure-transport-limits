from fractions import Fraction as Q
for m in (48,64,80,100):
 ell=Q(1,m); half=ell/2
 N=2*m*m
 V_A=ell+2*N*ell*ell*half
 V_B=3*m*m*ell**3
 assert V_A==V_B==Q(3,m)
 slab=(Q(2),Q(0),Q(0))
 pair1=(2*ell*half,2*ell**2,2*ell*half)
 pair2=(2*ell*half,2*ell*half,2*ell**2)
 Q_A=tuple(slab[i]+N*(pair1[i]+pair2[i]) for i in range(3))
 Q_B=(2*3*m*m*ell**2,)*3
 assert Q_A==Q_B==(6,6,6)
 assert (m//2-1)*(m//2)**2>4*m*m
 assert (m//2)**3>3*m*m
print("Nonintersecting cells: exact volume, normals and packing checks PASS")
for t in (Q(1,200),Q(1,32),Q(1,16),Q(1,3)):
 odd=3*t*(1-t)**2+t**3
 assert odd==(1-(1-2*t)**3)/2==3*t-6*t*t+4*t**3
for i in range(3):
 for j in range(3):
  assert sum(i!=k and j!=k for k in range(3))==1+(i==j)
assert 16**3==64**2 and Q(1,16)>Q(1,64)
print("Crossing-sheet volume, cubic packing and Frobenius count: PASS")
