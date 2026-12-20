from fractions import Fraction as F
vol=F(1,2); L=F(30); C=F(12); tau=F(9)
Hinner=L-C*vol; Houter=L
c=vol/Hinner+vol/Houter; w=vol/Hinner
d=w; e=w*w/c; m=w/c; gamma=tau/(1+tau*d)
low=gamma*m*m/(1-gamma*e); high=0
assert (Hinner,Houter,m,d,e,gamma,low,high)==(24,30,F(5,9),F(1,48),F(5,432),F(144,19),F(100,39),0)
newc=vol/(Hinner+tau*vol)+vol/Houter
assert 1/newc-1/c==low
print('two active layers: low-frequency coefficient 100/39; high-frequency coefficient 0')
print('rank-one calculation and independent two-layer equilibrium compliance agree exactly')
