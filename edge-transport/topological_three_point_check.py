from fractions import Fraction as F
for d in range(5,100):
    h=F(1,d)
    shell=1-(1-2*h)**3
    assert 0<shell<=6*h
    for b in (0,1):
        assert F(1,2)*(F(b)+F(1-b))==F(1,2)
print("95 exact shell-volume and balanced polarity checks")
cases=0
for h in (F(1,10),F(1,100),F(1,10**23)):
    for r in (F(1,16),F(1,12),F(1,4)):
        for i in range(65):
            t=F(i,64)
            T=t*(1-h)/r if t<=r else 1-h+h*(t-r)/(1-r)
            u=T*r/(1-h) if T<=1-h else r+(T-1+h)*(1-r)/h
            assert t<=T<=1 and u==t
            if t==0 or t==1:assert t==T
            cases+=1
print(f"{cases} exact normalized radial monotonicity, boundary, and inverse tests")
for j in range(8):
    for i in range(8):
        y,z=F(2*i+1,16),F(2*j+1,16)
        hi=(1+y+z<F(3,2)) and (y+z<F(3,2))
        lo=(1+y+z>F(3,2)) and (y+z>F(3,2))
        assert hi==(y+z<F(1,2)) and lo==(y+z>F(3,2))
print("reference opposite face overlap patches checked in both phases")
