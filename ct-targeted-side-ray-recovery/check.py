from fractions import Fraction as F
def primnorm2(parts):
    y=F(0); integ=F(0); E=F(0)
    for l,v in parts:
        r=y+l*v
        integ += l*(y*y+y*r+r*r)/3
        E += l*abs(v)
        y=r
    assert y==0
    return integ,E
for j in range(5,21):
    w=F(1,2**j)
    D,E=primnorm2([(w,1),(w,-1)])
    assert D==F(2,3)*w**3 and E==2*w
    g=F(1,4)
    D,E=primnorm2([(w,1),(g,0),(w,-1)])
    assert D>=g*w*w and E==2*w
    assert E*E<=4*D/g
print('exact triangular/cropped plateau traces',16)
print('no separation: phase L1 proportional to side L2^(2/3)')
print('known separation: plateau gives linear conditional stability')
print('PASS')
