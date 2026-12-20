from fractions import Fraction as F
a,b=F(3,2),F(1,2)
assert a/2+b/2==1
for t in [F(1,8),F(1,2),F(7,8)]:
    y=(t+t*t)/2; S=t+F(1,2); Et=1/S**3
    AL=t/(b*S); AR=(1-t)/(a*S)
    UL=t*t/(2*b); UR=(1-t)**2/(2*a)
    assert AL+AR==1/(a*b)
    assert UL/AL==S*t/2 and UR/AR==S*(1-t)/2
    assert S*Et*(UL/AL)**2==t*t/4
    assert -S*Et*(UR/AR)**2==-(1-t)**2/4
    assert y-t==(a-b)*(t*t/2-t/2)
    N=2*t**3-3*t*t+t; sig=6*t*t-6*t+1
    Nt=N/S; st=sig/S**2-N/S**3
    assert S*st==sig/S-N/S**2
    assert Nt/AL==b*N/t and -Nt/AR==-a*N/(1-t)
assert F(1,2)*(1+F(1,2))/2==F(3,8)
assert 2-3+1==0 and F(1,2)-1+F(1,2)==0
print("same nominal left/right rigidities with actual midpoint 3/8")
print("exact transformed balanced stress-force identities verified")
print("PASS")
