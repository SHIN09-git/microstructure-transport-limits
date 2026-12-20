from fractions import Fraction as Q
witnesses=0
for slopes,lengths in (
 ((Q(1),Q(-1)),(Q(1,2),Q(1,2))),
 ((Q(1),Q(-2),Q(3)),(Q(1,4),Q(1,2),Q(1,4))),
 ((Q(1,3),Q(-2,3),Q(1,9)),(Q(1,4),Q(1,4),Q(1,2)))
):
 if sum(a*t for a,t in zip(slopes,lengths))!=0:continue
 I=sum(t*a*a for a,t in zip(slopes,lengths))
 d3=[-u/I for u in slopes]
 d1=[u*u/I-1 for u in slopes]
 assert sum(t*a for t,a in zip(lengths,d3))==0
 assert sum(t*a for t,a in zip(lengths,d1))==0
 assert all(1+x+z*y==0 for z,x,y in zip(slopes,d1,d3))
 witnesses+=1
assert witnesses>=2
print("Exact periodic release witnesses:",witnesses)
for e in (Q(1,100),Q(1,11),Q(0),Q(2,3)):
 for lam in (Q(1,3),Q(1),Q(17),Q(10000)):
  cross=1/(1/lam+e*e)
  cap=min(lam,1/(e*e)) if e else lam
  assert cap/2<=cross<=cap
print("Exact crossover harmonic-mean comparison: PASS")
