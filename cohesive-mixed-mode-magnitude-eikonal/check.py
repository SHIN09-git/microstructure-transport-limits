from fractions import Fraction as F
A=F(1,4); h=(F(3),F(4))
tplus=tuple(A*a for a in h); tminus=(A*h[0],-A*h[1])
norm2=lambda x: sum(a*a for a in x)
assert norm2(tplus)==norm2(tminus)==F(25,16) and tplus!=tminus
assert min(1-A,1+A)>0
w=(F(1,50),-F(1,70))
x=tuple((1-A)*a-b for a,b in zip(h,w))
tn=tuple(A*a+b for a,b in zip(h,w)); t0=tuple(A*a/(1-A) for a in x)
assert tuple(a-b for a,b in zip(tn,t0))==tuple(a/(1-A) for a in w)
print("same magnitude, different vectors, common anchor, both fixture maps stable")
print("same-jump traction perturbation is the dual-gradient perturbation divided by 1-A")
print("PASS")
