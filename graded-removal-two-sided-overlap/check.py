from fractions import Fraction as F
for t in [F(1,4),F(1,3),F(1,2),F(2,3),F(3,4)]:
    DL=t**3/12; DR=(1-t)**3/12; D0=F(1,12)
    p=t/2; q=(1-t)/2; delta=D0-DL-DR
    assert delta==t*(1-t)/4
    assert (p+q)**2/delta==1/(t*(1-t))
    Th=t/(1-t)
    z=q/(p+q)
    Overlap_f=(1-t)**2/2; Overlap_g=t*t/2
    assert Overlap_f**2==z*z*delta/Th
    assert Overlap_g**2==(1-z)**2*delta*Th
    assert Overlap_f-Overlap_g==F(1,2)-t
tt=[F(1,4),F(1,2),F(3,4)]
L=[t*t/2 for t in tt]
assert (L[2]-L[1])/(tt[2]-tt[1])-(L[1]-L[0])/(tt[1]-tt[0])==F(1,4)
# Positive variable E(z)=1+z: between-variance decomposition.
def moment(t,k): return t**(k+1)/(k+1)+t**(k+2)/(k+2)
def bend(ms):
    A,B,C=ms; return C-B*B/A
all_m=[moment(F(1),k) for k in range(3)]
for t in [F(1,4),F(1,2),F(3,4)]:
    left=[moment(t,k) for k in range(3)]
    right=[v-w for v,w in zip(all_m,left)]
    A,B,_=left; a,b,_=right
    assert bend(all_m)-bend(left)-bend(right)==A*a/(A+a)*(B/A-b/a)**2
print("opposed curvature variance, logit slope and three-point calibration identities verified")
print("PASS")
