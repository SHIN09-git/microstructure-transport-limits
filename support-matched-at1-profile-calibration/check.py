from fractions import Fraction as F
I=(F(1,2),F(3,2),F(3,2),F(1,2))
L=F(1,4)
inv=sum(L/d for d in I)
lam2=inv/2
assert lam2==F(2,3)
f=F(0); heights=[F(0),F(0)]
for d in I:
    nxt=f+L/d/inv
    mid=(f+nxt)/2
    heights[0]+=L*d*mid
    heights[1]+=L*d*(1-mid)
    f=nxt
assert f==1 and heights==[F(1,2),F(1,2)]
assert sum(L/(2*lam2*d) for d in I)==1
print("Shared exact pin heights and calibration: H_L=H_R=1/2, lambda^2=2/3")
for beta in (F(1,7),F(1,3),F(1,2),F(2,3),F(1)):
    assert (beta+1)*(2*beta/(beta+1))==2*beta
    assert 1+(beta-1)/(beta+1)==2*beta/(beta+1)
    assert (beta+1)*(beta/(beta+1))==beta
print("Both raw-noise exponent balances: PASS")
