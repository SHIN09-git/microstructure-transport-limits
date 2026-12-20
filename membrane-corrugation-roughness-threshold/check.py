from fractions import Fraction as F
sets=(((F(2),F(3)),(F(5),F(-2)),(F(9,2),F(1,3))),
      ((F(3),F(1,2)),(F(7),F(4)),(F(11),F(2,7))))
for data in sets:
 C=sum(r*r/d for d,r in data)
 for l in (F(-2),F(1,2),F(2),F(7,3)):
  x=[l*r/(d*C) for d,r in data]
  assert sum(r*z for (d,r),z in zip(data,x))==l
  assert sum(d*z*z for (d,r),z in zip(data,x))==l*l/C
 for beta in (F(1,3),F(2),F(7)):
  l=2*beta*C/(1+2*beta*C)
  assert l*l/C+2*beta*(1-l)**2==2*beta/(1+2*beta*C)
print("Exact diagonal compliance and crossover minimizer: PASS")
for m in range(2,40,2):
 k=2**m
 slope=F(1,2**(m//2))
 Fhat=slope/k
 assert k**3*Fhat**2==1
print("Exact even-dyadic divergence scale: PASS")
