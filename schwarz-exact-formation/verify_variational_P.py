
from collections import defaultdict
from itertools import product
from fractions import Fraction as F
sel={(1,0,0):93626,(1,1,0):-9233,(2,0,0):-19212,(2,1,0):451,(1,2,0):387,(3,0,0):3550,(2,2,0):290,(3,1,0):104,(1,1,1):-8242,(1,2,1):1893,(2,1,1):6080,(2,2,1):-1287,(3,1,1):-1313}
def spectrum():
 A=defaultdict(F); A[(0,0,0)]=F(1)
 modes=[(k,-sel[p]) for k in product(range(1,4),range(-3,4),range(-3,4))
        if (p:=(k[0],*sorted(map(abs,k[1:]),reverse=True))) in sel]
 def add(k,v):
  p=tuple(sorted(map(abs,k),reverse=True))
  if sum(p)%2 or p==(0,0,0):A[p]+=v
 for k,d in modes:
  add(k,F(2*d*k[0],100000))
  for l,f in modes:
   val=F(d*f*sum(a*b for a,b in zip(k,l)),2*10**10)
   add(tuple(a-b for a,b in zip(k,l)),val)
   add(tuple(a+b for a,b in zip(k,l)),val)
 return {k:v for k,v in A.items() if v}
A=spectrum()

# Proposed centres from floating analytic-geometry integration. They are NOT certified.
hat_candidate={(1, 0, 0): 1669744, (1, 1, 1): -605405, (2, 1, 0): -147013, (2, 2, 1): 186608, (3, 0, 0): -184244, (3, 1, 1): 158216, (3, 2, 0): -63259, (3, 2, 2): -128504, (3, 3, 1): -25224, (3, 3, 3): 95852, (4, 1, 0): 20316, (4, 2, 1): -46766, (4, 3, 0): 65670, (4, 3, 2): 58702, (4, 4, 1): -31902, (5, 0, 0): 61696, (5, 1, 1): -59109, (5, 2, 0): 44580, (5, 2, 2): 55166, (5, 3, 1): -18157, (6, 1, 0): -5470, (6, 2, 1): 14793}
assert set(hat_candidate)==set(A)-{(0,0,0)}
Bd=F(1,500000)
E0=A[(0,0,0)]/2+sum(A[k]*F(n,10**7) for k,n in hat_candidate.items())
amp=sum(abs(A[k]) for k in hat_candidate)
upper=E0+Bd*amp
Es=A[(0,0,0)]
eta=F(1,10000)
ueta=upper+eta*(Es-upper)
pole=(eta*eta+4*eta+1)/(3*(eta+1))
assert upper<F(332129,10**6) and ueta<pole
print("Expected independently certified Fourier input bounds:", len(hat_candidate), "each error <=", Bd)
print("Exact rational consequences from certified Fourier inputs: E0 upper", upper, "F lower",float(1/upper))
print("Finite contrast eta:",eta, "strict Eq.30 deficit >", float(pole-ueta))


h=F(1,500); B=(h*h+4*h+1)/(3*(h+1)); dp=B-upper-h*(Es-upper)
c0=(h-1)**4/12/((1+h)/2)**3
v=dp*4*h/(1+h)**2/c0
assert v>F(67,10**7)
print("normalized spectral variance > 6.7e-6")
