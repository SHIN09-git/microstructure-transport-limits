from fractions import Fraction as F
K,G,R=F(2),F(3),F(1)
C0=12*K*G/(K+4*G/3)
assert C0==12
b2=F(1,16); L=F(30)
rates=[]
for s in (F(0),F(1),F(3),F(6),F(100)):
    k=s/R
    tau_normalized=9*k*(R/3)/(1+k*R/(3*K))
    assert tau_normalized==9*K*s/(3*K+s)
    rates.append(L+(-C0+tau_normalized)*b2)
assert rates==sorted(set(rates))
assert rates[0]==F(117,4) and rates[3]==F(477,16)
print('free and s=6 moving mode factors 117/4 and 477/16; unchanged orthogonal modes 30')
print('five exact spring responses strictly ordered; factors multiply each selected mobility eigenvalue')
