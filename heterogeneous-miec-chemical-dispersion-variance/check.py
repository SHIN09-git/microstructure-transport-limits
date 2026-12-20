from fractions import Fraction as F
S=F(4); t=[F(1,4),F(3,4)]; A=[S*x*(1-x) for x in t]
a=t
w=[1/x for x in A]+[F(1),F(1)]; xs=t+a
mean=sum(wj*x for wj,x in zip(w,xs))/sum(w)
assert mean==F(1,2)
spread=sum(wj*(x-mean)**2 for wj,x in zip(w,xs))
Ri=sum(1/(S*x) for x in t)+sum(1-x for x in a)
Re=sum(1/(S*(1-x)) for x in t)+sum(x for x in a)
dc=Ri*Re/(Ri+Re)
hf=2/S+sum(x*(1-x) for x in a)
assert (Ri,Re,dc,hf,spread)==(F(7,3),F(7,3),F(7,6),F(7,8),F(7,24))
assert dc-hf==spread
print("locally matched ends do not hide the two-layer bulk split mismatch")
print("DC 7/6, high-frequency 7/8, weighted chemical spread 7/24")
