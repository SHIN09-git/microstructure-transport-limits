from fractions import Fraction as F
R=F(1); dL=dR=F(1)
stiff=dL+1/(R+1/dR)
for beta in (F(1,4),-F(1,4),-F(2,5)):
    h=1+beta*R
    dl=dL-beta; dr=h*(dR*h+beta); RR=R/h
    assert 0<dl<stiff and dr>0 and RR>0
    assert dl+1/(RR+1/dr)==stiff
    if beta==F(1,4): assert (RR,dl,dr)==(F(4,5),F(3,4),F(15,8))
print("one-sided stiffness invariant over three positive/negative admissible amplitude gauges")
print("inverse string normalization uses physical Robin continuation by a massless segment")
