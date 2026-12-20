import math
def f(v,k):return math.atan(k*math.tan(v))
pi2=math.pi/2
def br(f,a,b):
 fa=f(a)
 assert fa*f(b)<=0
 for _ in range(65):
  x=(a+b)/2;v=f(x)
  if fa*v>0:a=x;fa=v
  else:b=x
 return (a+b)/2
m=2.;k=math.sqrt(m)*1.015;K=m/k
w=lambda s:f(s,k)-K*s
th=br(w,1e-5,pi2)
def par(theta):
 theta2=br(lambda y:w(y)+w(theta),th,pi2)
 return 1/(theta+theta2),math.tan(theta),math.tan(theta2)
def r(L,p):
 a,b,c=p
 def H(x):return a*x*(math.atan(b*x)+math.atan(c*x))-L
 hi=1.
 while H(hi)<0:hi*=2
 x=br(H,0,hi)
 return 1/(x*x)
for u in (th*.01,th*.2,th*.9,th*.99):
 p=par(u)
 assert abs(r(1.,p)-1)<1e-10 and abs(r(2.,p)-1/(k*k))<1e-10
for L in (.4,1.3,3.,8.):
 d0=r(L,par(th*.05))-r(L,par(th*.01))
 d1=r(L,par(th*.99))-r(L,par(th*.95))
 assert d0*d1<0,(L,d0,d1)
print("illustrative common two-reading fiber and reversal for four third widths")
print("PASS")
