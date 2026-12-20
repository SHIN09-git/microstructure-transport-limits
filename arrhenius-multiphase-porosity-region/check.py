from fractions import Fraction as F
A=[F(3),F(8,7),F(2,5)];w=[F(2,5),F(3,10),F(3,10)]
Aw=sum(a*p for a,p in zip(A,w));Hw=1/sum(p/a for a,p in zip(A,w))
par=[p*Hw/a for a,p in zip(A,w)]
ser=[p*a/Aw for a,p in zip(A,w)]
assert sum(par)==sum(ser)==1 and Hw<Aw
assert sum(a*p for a,p in zip(A,par))==Hw
assert 1/sum(p/a for a,p in zip(A,ser))==Aw
assert [a*p/Hw for a,p in zip(A,par)]==w
assert [Aw*p/a for a,p in zip(A,ser)]==w
for phi in (F(1,20),F(1,3),F(21,25)):
 for ratio in (F(1,100),F(2,3),F(1)):
  K=phi*Aw*ratio
  f=K/Aw
  assert 0<f<=phi<1 and 0<=phi-f<1-f
a,b,K,phi=F(26,100),F(7,1000),F(1,10),F(4,5)
cap=F(1,5)+F(3,20)*(a-K/phi)/(a-b)
assert F(2800,10000)<cap<F(2801,10000)
print("exact phase-weight constructions, disconnected volume allocation and porous slope cap")
print("illustrative porous cap (eV):",float(cap))
print("PASS")
