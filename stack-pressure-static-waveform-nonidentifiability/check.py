from fractions import Fraction as F
e=F(5,4); inv=1/e; eta=F(1,2)
def damage(sign):
    return (1+sign*eta)*inv+(1-sign*eta)*e
assert (damage(1),damage(-1))==(F(73,40),F(91,40))
assert damage(1)<2<damage(-1)
print('equal static pathway curves; same scheduled pressure gives 73/40 versus 91/40')
delta=F(1,16); eps=F(1,4096); M3=F(3,2)
assert eps/delta+M3*delta*delta/6==F(5,1024)
print('illustrative central-direction-error envelope: 5/1024')
