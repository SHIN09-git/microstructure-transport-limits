from fractions import Fraction as F
g=(F(1),-F(1,100),-F(1))
c=(F(201,600),F(1,3),F(199,600))
q=(F(1),F(66190,705551),-F(1919,14399))
fold=(F(1),F(20096,130977),-F(6137,130977))
la=F(40,143)
k=la/(1+la)
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def checks(q,z):
 a=tuple(y/(x+z) for x,y in zip(g,q))
 assert min(a)>0
 assert z*sum(a)==k*sum(q) and z==la*dot(a,g)/sum(a)
 assert tuple(x*(t+z) for x,t in zip(a,g))==q
 d1=sum(y*x/(x+z)**2 for x,y in zip(g,q))
 d2=-2*sum(y*x/(x+z)**3 for x,y in zip(g,q))
 return a,d1,d2
assert sum(c)==1 and min(c)>0 and dot(c,g)==0
d=tuple(a-b*sum(q) for a,b in zip(q,c))
assert sum(d)==0 and dot(d,g)==dot(q,g)>0
a,u,_=checks(q,F(1,10))
b,v,_=checks(q,F(1,50))
assert u>0 and v<0 and b[1]/a[1]==9
h=(c[1],-c[0],F(0))
assert dot(c,h)==0
def energy(a): return dot(a,[x*x for x in h])+la*dot(a,h)**2/sum(a)
ratio=energy(b)/energy(a)
assert ratio==F(166220908994619,26424332034619)>F(629,100)
z=F(1,20)
_,f1,f2=checks(fold,z)
assert f1==0 and f2==F(8152000,175959)>0
assert z/(g[1]+z)-k==F(755,732)>0
def ci(s):
 return tuple(x/(sum(q)+s*y) for x,y in zip(q,g))
assert min(ci(F(6,5)))>0 and min(ci(F(13,10)))>0
assert sum(ci(F(6,5)))>1>sum(ci(F(13,10)))
print("ideal reference composition: rational sign bracket PASS")
print("positive tracer branching factor:", b[1]/a[1])
print("second-drive dissipation ratio:", ratio)
print("fold second derivative:", f2)
print("PASS")
