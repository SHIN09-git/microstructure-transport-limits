from fractions import Fraction as F
f=F(1,4); t=F(3,4)
m=min(f,(1-f)*(1-t)/t)
remaining=f-m; beta=m/(1-t)
assert (m,beta,remaining)==(F(1,4),F(1),0)
f=F(1,5); t=F(9,10)
m=min(f,(1-f)*(1-t)/t)
beta=m/(1-t)
remaining=f-m
assert m/f==F(4,9) and beta+remaining==1
assert m/(1-t)+remaining==1
s=-F(3,4)
# c1(s)=1+s/(s+1), c2(s)=1, a'=1/(s+1)^2
a=s/(s+1); a_prime=1/(s+1)**2
tt=-1/a
mult=1/((-s)*tt**2*a_prime)
assert tt==F(1,3) and mult==F(3,4)
print("sharp two-layer strength allocation and physical pole multiplier 3/4")
