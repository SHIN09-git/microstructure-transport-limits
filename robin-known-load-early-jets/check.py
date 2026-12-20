from fractions import Fraction as F
m2=F(1);m3=F(35,32)
vals=[]
for p in (F(5,4),F(7,4)):
 q=p*(p-m2)/2
 assert q>0 and 0<p*p-4*q
 P2=p*p-2*q;P3=p*P2-q*p;P4=p*P3-q*P2;S=1/p
 assert S*p==1 and S*P2==m2 and S*P3==m3
 v=S*P4
 assert v==p*(m3-m2*m2)+m2*m3
 assert (v-m2*m3)/(m3-m2*m2)==p
 vals.append(v)
assert vals[0]!=vals[1]
p=F(3,2)*m2
v=p*(3*m2-p)/2
assert 3*m2-2*p==0 and v-m2*m2==m2*m2/8>0
print("three-term exact Robin alias, fourth-term separation and symmetric-rank check")
print("PASS")
