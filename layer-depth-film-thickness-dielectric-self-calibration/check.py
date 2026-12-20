from fractions import Fraction as F
d,ep,sn,st=F(2),F(5),F(7),F(11)
w1,w2=F(1),F(3)
G=lambda w,t,eps,s:(s/t,w*eps/t) # 1/R
K=lambda w,t,eps,s:(s*t,w*eps*t)
p=(G(w2,d,ep,sn)[1]-G(w1,d,ep,sn)[1])/(w2-w1)
q=(K(w2,d,ep,st)[1]-K(w1,d,ep,st)[1])/(w2-w1)
assert q/p==d*d and q==10 and p==F(5,2)
L=F(7,3)
for w in (w1,w2):
    assert G(w,L*d,L*ep,L*sn)==G(w,d,ep,sn)
    assert K(w,L*d,ep/L,st/L)==K(w,d,ep,st)
assert L*d!=d and L*ep!=ep/L
print("exact ratio recovers thickness squared 4 under isotropy, while the anisotropic gauge preserves every sheet readout")
print("PASS")
