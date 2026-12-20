from fractions import Fraction as F
ts=lambda l:-l/(1-l)
def sign(l):
    t=ts(l)
    p=(1+t)*(1+3*t)/(1+F(5,3)*t)
    q=1+F(7,3)*t
    return p*q<0
pts=[F(1,10), F(27,100),F(1,3),F(2,5),F(3,4),F(2)]
assert [sign(x) for x in pts]==[False,True,False,True,False,False]
Mnorm=1/(F(1,3)/1+F(2,3)/3)
Mtan=F(1,3)*1+F(2,3)*3
assert Mnorm*Mtan==F(21,5)
print("isotropic two extrinsic bands: (1/4,3/10) and (3/8,1/2)")
print("shared intrinsic mass squared 21/5")
