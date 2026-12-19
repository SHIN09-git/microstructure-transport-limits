from fractions import Fraction as F
d=3;s=F(1,2);phi=1-s;Bs=Gs=F(1);Bp=F(1,5);Gp=F(1,10)
t=F(d,2*(d-1))/Gs
cs=1/Bs+t;cp=1/Bp+t
C=1/(s/cs+phi/cp)
pP=C/cp
qH=C-t
a=1/(2*Gp)-1/(2*Gs)
B=max((d-1)**2/a,F(d)/cp)
assert qH==F(29,15) and pP==F(7,15) and B==F(8,9)
# Multiplying the denominator by pi^2 removes lambda_1=4*pi^2 and lambda_*=8*pi^2.
A_R=2*Gs*(d-1)**2/8
A_P=B/(4*s)
slope=F(d)*(1-pP)**2/(A_R+A_P)
assert slope==F(192,325)
print("two-phase example q_HS:",qH,"p_* in soft phase:",pP)
print("small-k required q gap coefficient / pi^2:",slope)
print("void-limit cubic coefficient / pi^2:", F(d)/A_R)
# Degenerate bulk equality: contrast only in shear; C/cp=1, functional constant stress.
assert 1/(s/cs+phi/cs)/cs==1
# Equal shear: for mean-one p_* the projected stress can attain the pressure bound.
assert s*C/cs+phi*C/cp==1
print("both one-contrast degeneracies are algebraically consistent")
