"""Rational independent constraint derivatives for the film shape gauge."""
from fractions import Fraction as F
# rho=1+(1/5)sin, C=1+(1/10)cos(4*pi*y)
def row(r):
    c=1+F(1,10)*(1-2*((r-1)/F(1,5))**2)
    return [r**-3,r,r-1,c*r]
A=[row(x) for x in (F(21,25),F(24,25),F(27,25),F(29,25))]
p=F(1)
for j in range(4):
    i=next(i for i in range(j,4) if A[i][j])
    if i!=j:A[i],A[j]=A[j],A[i];p=-p
    d=A[j][j];p*=d
    A[j]=[z/d for z in A[j]]
    for i in range(j+1,4):
        d=A[i][j]
        A[i]=[x-d*y for x,y in zip(A[i],A[j])]
assert p
print("four independent physical aggregate derivative rows; exact determinant",p)
print("holding thickness, tangential total, reaction total and storage total leaves one free depth profile direction")
