from fractions import Fraction as Q
for gamma in (Q(1,3),Q(1,2),Q(2,3)):
    pitch=1-gamma/2
    count=-2*pitch
    area=count+2
    side=count+1+gamma
    elastic=count+4-3*gamma
    correction=-count-1
    assert (area,side,elastic,correction)==(gamma,2*gamma-1,2-2*gamma,1-gamma)
    print(gamma,pitch,count,area,side,elastic,correction,2-gamma)
