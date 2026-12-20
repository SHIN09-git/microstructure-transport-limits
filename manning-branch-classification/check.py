from fractions import Fraction as F
g=(F(1),-F(1,100),-F(1))
q=(F(1),F(66190,705551),-F(1919,14399))
k=F(40,183)
def read(g,q,w):
 d=tuple(1+x*w for x in g)
 assert all(x*y>0 for x,y in zip(d,q))
 f=sum(x/y for x,y in zip(q,d))-k*sum(q)
 f1=-sum(x*y/z**2 for x,y,z in zip(q,g,d))
 f2=2*sum(x*y*y/z**3 for x,y,z in zip(q,g,d))
 assert f2>0
 return f,f1,f2
l=read(g,q,F(10));r=read(g,q,F(50))
assert l[0]==r[0]==0 and l[1]<0<r[1]
assert read(g,q,F(20))[0]<0
fold=(F(1),F(20096,130977),-F(6137,130977))
f=read(g,fold,F(20))
assert f[0]==f[1]==0 and f[2]==F(8152000,175959)/20**4
g0=(F(1),F(2),-F(1));q0=(F(1),F(2),-F(1,5))
assert read(g0,q0,F(11,10))[0]>0>read(g0,q0,F(10))[0]
g1=(F(-1),F(2),-F(1));q1=(F(1),F(2),-F(1))
# g_1 requires w<1 while g_3 requires w>1.
assert -1/g1[0]==-1/g1[2] and q1[0]>0>q1[2]
print("exact two-branch, fold, unique-branch and empty-sign-interval diagnostics")
print("PASS")
