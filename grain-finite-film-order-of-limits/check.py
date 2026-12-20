
from fractions import Fraction as F
for delta in [F(1,20),F(1,200),F(1,10000)]:
    for s in [delta**2,delta,F(1,100)]:
        t=s/delta; alpha=t/(1+t)
        Rt=1/(1-delta+delta/(1+t))
        Rn=1+s
        lead=s/(1+t)
        assert Rt-1 == lead/(1-lead) and Rn-1==s
        assert (Rt-1)-lead==lead*lead/(1-lead)
print("exact laminate: normal excess s, tangential excess s/(1+t)/(1-s/(1+t))")
for t,value in [(F(0),F(3)),(F(1),F(2)),(F(2),F(5,3))]:
    assert 1+2/(1+t)==value
for t in [F(1,17),F(1),F(23)]:
    a=t/(1+t)
    assert a*a+t*(1-a)**2==a
    assert -a-2*a*t+t*t/(1+t)==-t
print("uniform-host primal/dual local leading terms match exactly")
print("cubic fabric normalized slopes: t=0 -> 3, t=1 -> 2, t->infty -> 1")
