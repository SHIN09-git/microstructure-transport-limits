from fractions import Fraction as F
from math import comb
from collections import Counter
a=F(7,3);B=[F(3),F(1)];Et=[F(17,10),F(23,10)]
Ls=[[ (a-t)*e for e in Et] for t in B]
P=[(e,a*e,F(1,2)) for e in Et]
Q=[]
for x in Ls[0]:
 for y in Ls[1]:
  e=(y-x)/2
  Q.append((e,x+3*e,F(1,4)))
assert min(e for e,x,w in Q)>0
def law(P,t):
 d=Counter()
 for e,x,w in P:d[x-t*e]+=w
 return d
def M(P,i,j):return sum(w*e**i*x**j for e,x,w in P)
def res(P):
 ve=M(P,2,0)-M(P,1,0)**2;vx=M(P,0,2)-M(P,0,1)**2
 cov=M(P,1,1)-M(P,1,0)*M(P,0,1)
 assert ve>0
 return vx-cov**2/ve
assert all(law(P,t)==law(Q,t) for t in B)
assert res(P)==0<res(Q)
assert law(P,F(2))!=law(Q,F(2))
def interp(pts,t):
 v=0
 for j,(b,z) in enumerate(pts):
  p=z
  for k,(u,_) in enumerate(pts):
   if j!=k:p*=F(t-u,b-u)
  v+=p
 return v
for k in range(5):
 pts=[(b,sum(w*(x-b*e)**k for e,x,w in Q)) for b in range(1,k+2)]
 for t in (F(0),F(7,5),F(19,7)):
  assert interp(pts,t)==sum(comb(k,i)*(-t)**i*M(Q,i,k-i) for i in range(k+1))
print("two-curve graph versus off-graph collision; three-curve residual separation")
print("fourth-degree mixed moment interpolation PASS")
