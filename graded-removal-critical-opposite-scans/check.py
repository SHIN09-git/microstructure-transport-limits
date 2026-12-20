from fractions import Fraction as F
c=F(1,2)
def I(t,k):return t**(k+1)/F(2*(k+1))+t**(k+2)/F(k+2)
all_m=[I(F(1),k) for k in range(3)]
L=[I(c,k) for k in range(3)]; R=[u-v for u,v in zip(all_m,L)]
AL,BL,CL=L; AR,BR,CR=R
A0,B0,C0=all_m
ml=BL/AL; mr=BR/AR
dl=c-ml; dr=mr-c
e=F(1); ep=F(1); r=F(1); rp=F(1,2); rpp=-F(1,4)
mlp=e*dl/AL; mrp=e*dr/AR
mlpp=ep*dl/AL+e*(1-mlp)/AL-e*e*dl/AL**2
mrpp=ep*dr/AR+e*(mrp-1)/AR+e*e*dr/AR**2
p=r*dl; q=r*dr
pp=rp*dl+r*(1-mlp); qp=rp*dr+r*(mrp-1)
ppp=rpp*dl+2*rp*(1-mlp)-r*mlpp
qpp=rpp*dr+2*rp*(mrp-1)+r*mrpp
bend=lambda A,B,C:C-B*B/A
Delta=bend(*all_m)-bend(*L)-bend(*R)
Dp=q*q-p*p
K=(p+q)**2/Delta
Kp=2*(p+q)*(pp+qp)/Delta-(p+q)**2*Dp/Delta**2
H=1/p+1/q; Hp=-pp/p**2-qp/q**2
R0=pp/p-qp/q+K
R1=ppp/p-(pp/p)**2-qpp/q+(qp/q)**2+Kp
rr=R0/H; rr1=(R1*H-R0*Hp)/H**2
assert rr==r and rr1==rp
beta=rr1/rr
LL=rr**2/(beta+rr/p-pp/p); RR=rr**2/(qp/q-beta+rr/q)
assert LL==AL and RR==AR
assert LL*(c-p/rr)+RR*(c+q/rr)==B0
assert LL+RR==A0
print("nonconstant E: reconstructed full A,B =",A0,B0)
print("single-cut E and E' =",rr**2,2*rr*rr1)
print("PASS")
