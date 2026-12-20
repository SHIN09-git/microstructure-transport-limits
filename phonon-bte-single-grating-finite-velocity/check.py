from fractions import Fraction as F
v=[F(-2),F(0),F(3)]
a=[F(1),F(3),F(4)]
p=[F(1,4),F(1,2),F(1,4)]
for q in [F(-2),F(1,3)]:
    for x in [F(-4),F(-7,2),F(-1),F(0),F(3)]:
        for vj in v+[F(1)]:
            z=F(0)
            for k,ak,w in zip(v,a,p):
                if k==vj: continue
                z-=w*q*(k-vj)**2/((x+ak)**2+(q*(k-vj))**2)
            assert q*z<0
print('exact nonvanishing fixed-cut sign certificates: PASS')
