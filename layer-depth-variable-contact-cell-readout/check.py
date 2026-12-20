from fractions import Fraction as F
for J in (1,16,64):
    S=lambda p:sum(F(1,(2*j+1)**p) for j in range(J))
    H=lambda p:2*2**p*S(p); Q=lambda p:4**p*S(p)
    assert Q(3)/Q(2)==2*H(3)/H(2)
c=[F(1,3),F(1,7),F(0),F(2),F(1,11),F(1,9),F(7,3),F(1,2)]
f=[(-1)**j for j in range(len(c))]
z=F(9,5); m=sum(c)/len(c)
v=[s*(z+x) for s,x in zip(f,c)]
d=[s*x for s,x in zip(f,v)];mean=sum(d)/len(d)
assert [x-mean for x in d]==[x-m for x in c]
J=F(171,100);h=F(1,17)
vhalf=m+h*J;vquarter=m+2*h*J
assert 2*vhalf-vquarter==m and (vquarter-vhalf)/J==h
print("exact finite odd-denominator ratios, arbitrary cell contact deviations, and mean cancellation pass")
print("PASS")
