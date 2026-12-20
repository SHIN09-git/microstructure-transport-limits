from fractions import Fraction as Q
beta,tau=Q(1),Q(1)
s=(Q(1),Q(2)); c=sum(s)/len(s)
a=[beta*c/x for x in s]
transform=sum(1/(tau+x) for x in a)/len(a)
bent=1/transform
straight=tau+beta
assert bent==Q(35,17)>straight
assert 1/(sum(1/x for x in a)/len(a))==beta
assert 1/(2+1/bent)==Q(35,87)>Q(2,5)
plateau=sum(a)/2-beta
assert plateau==Q(1,8)>bent-straight
assert Q(1,2)+Q(1,4)==Q(3,4)
print("contact: straight",straight,"critical curved",bent,"zero-leakage matched",beta)
print("unit outer voltage: straight 2/5, curved 35/87; large-tau excess",plateau)
