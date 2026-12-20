from fractions import Fraction as F
a=[F(1),F(2),F(4)];v=[F(-2),F(1),F(3)];p=[F(1,3)]*3
for q in [F(-1),F(1,3)]:
    for y in [F(-1),F(0),F(2)]:
        for a0 in [F(1),F(3),F(4)]:
            t=1-sum(w*(aj-a0)**2/((aj-a0)**2+(y+q*vj)**2) for w,aj,vj in zip(p,a,v) if aj!=a0)
            assert t>0
        v0=-y/q
        for x in [F(-4),F(-2),F(1)]:
            u=-q*sum(w*(vj-v0)**2/((x+aj)**2+(y+q*vj)**2) for w,aj,vj in zip(p,a,v) if vj!=v0)
            assert u*q<0
print('exact horizontal imaginary and vertical real nonvanishing: PASS')
