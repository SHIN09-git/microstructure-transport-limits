import math
def f(a,k):return math.atan(k*math.tan(a))
def ang(s,R):
 return (math.atan(math.sin(s)/(R+math.cos(s))),
         math.atan(R*math.sin(s)/(1+R*math.cos(s))))
def gp(s,R,k):return sum(f(a,k) for a in ang(s,R))/s
for R in (.3,1.,math.sqrt(2),4.):
 mx=math.acos(-min(R,1/R))
 for k in (1.1,2.,4.):
  g=[gp(mx*j/100,R,k) for j in range(1,100)]
  assert all(a>b for a,b in zip(g,g[1:]))
t0,t1=math.pi/6,math.pi/4
s=t0+t1;R=math.sin(t1)/math.sin(t0);k=2
m=k*sum(f(a,k) for a in (t0,t1))/s
a,b=0.,math.acos(-1/R)
for _ in range(45):
 t=(a+b)/2
 if gp(t,R,k)>m/k:a=t
 else:b=t
x=(a+b)/2
assert abs(x-s)<1e-12
assert max(abs(u-v) for u,v in zip(ang(x,R),(t0,t1)))<1e-12
print("illustrative asymmetric Robin phase, monotonicity and two-length recovery")
print("PASS")
