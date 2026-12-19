def step0():
 from math import isqrt
 from fractions import Fraction as F
 # Exact dyadic basic arithmetic, interval inclusive outward; tuple bounds scaled by Q.
 Q=2**80
 def ib(x):return(x*Q,x*Q)
 def plus(a,b):return(a[0]+b[0],a[1]+b[1])
 def neg(a):return(-a[1],-a[0])
 def sub(a,b):return plus(a,neg(b))
 def times(a,b):
  p=[x*y for x in a for y in b]; return min(p)//Q,-(-max(p)//Q)
 def divide(a,b):
  assert b[0]>0
  ds=[(x*Q,y) for x in a for y in b];return min(x//y for x,y in ds),max(-(-x//y) for x,y in ds)
 def sq(a):
  assert a[0]>=0
  return times(a,a)
 def root(a):
  assert a[0]>=0
  return isqrt(a[0]*Q),isqrt(a[1]*Q)+1
 def pow4(a):return sq(sq(a))
 def lower(a):return F(a[0],Q)
 def upper(a):return F(a[1],Q)
 U=ib(1); C=sub(ib(2),root(ib(3))); C4=pow4(C)
 def I(N):
  A=[ib(0)]*3
  for j in range(N+1):
   assert not (j*Q)%N
   u=(j*Q//N,)*2
   t=sub(U,sq(u));t2=sq(t);t4=sq(t2)
   B=divide(ib(2),root(times(times(plus(U,t),plus(U,t2)),sub(U,times(C4,t4)))))
   m=1 if j in [0,N] else 2 if j%2==0 else 4
   for k,tt in enumerate((U,t,t2)):
    A[k]=plus(A[k],times(ib(m),times(B,tt)))
  # For complex |u-u0|<1/20, t within .103 of [0,1], all denominator factors >.89 and |integrand|<4. Cauchy then composite Simpson.
  err=F(24*4*20**4,180*N**4)
  return [(lower(a)/(3*N)-err,upper(a)/(3*N)+err) for a in A]
 
 A=I(16384)
 targets=(1.3121582418139495,.7864132466297338,.5999993349446541)
 for interval,x in zip(A,targets):
  assert F(float(x))-F(14,10**13)<interval[0]<interval[1]<F(float(x))+F(14,10**13)
 print('Branch anchors certified against integrator binary64 constants')
 
step0()

def step1():
 from fractions import Fraction as F
 from math import isqrt
 D=2**110
 def interval(x): n=F(x)*D; return (n.numerator//n.denominator,-(-n.numerator//n.denominator))
 def add(x,y): return (x[0]+y[0],x[1]+y[1])
 def sub(x,y):return(x[0]-y[1],x[1]-y[0])
 def mul(x,y):
  a=[u*v for u in x for v in y]; return min(a)//D,-(-max(a)//D)
 def scale(x,n):
  a=[n*u for u in x];return(min(a),max(a))
 def idiv(x,d):
  assert d>0
  return x[0]//d,-(-x[1]//d)
 def div(x,y):
  assert y[0]>0
  return min(u*D//v for u in x for v in y),max(-(-u*D//v) for u in x for v in y)
 def lp(x,n):
  a,b=F(1),x
  for j in range(1,n): a,b=b,((2*j+1)*x*b-j*a)/(j+1)
  return b
 def ilp(x,n):
  a,b=interval(1),x
  for j in range(1,n): a,b=b,idiv(sub(scale(mul(x,b),2*j+1),scale(a,j)),j+1)
  return b
 # Guesses are only to bracket; all signs, count, and widths checked from rational recurrence.
 n=22
 seeds=[69739,207860,341936,469356,587640,694487,787817,865813,926957,970060,994295]
 B=[]
 for a in seeds:
  lo,hi=F(a-2,10**6),F(a+2,10**6)
  assert 0<lo<hi<1 and (not B or lo>B[-1][1])
  test=lp(lo,n)>0
  assert (lp(hi,n)>0)!=test
  for _ in range(80):
   m=(lo+hi)/2; p=lp(m,n)
   assert p
   if (p>0)==test:lo=m
   else:hi=m
  B.append((lo,hi))
 assert len(B)*2==n
 W=[]
 for lo,hi in B:
  x=interval(lo)[0],interval(hi)[1]
  p=ilp(x,n-1)
  y=mul(p,p)
  w=div(scale(sub(interval(1),mul(x,x)),2),scale(y,n*n))
  assert w[0]>0
  W.append(w)
 assert sum(w[0] for w in W)<D<sum(w[1] for w in W)
 print('Exact rational sign brackets all nodes and positive/normalized enclosed weights')
 print('Maximum node width', float(max(b-a for a,b in B)))
 print('Maximum weight width', float(max(F(b-a,D) for a,b in W)))
 print('positive-node seeds',seeds)
 
 GN=[0.06973927331972222121384179611773431749129894749450464531,0.2078604266882212854788465339194951926905514764942761730,0.3419358208920842251581474204285559739761716536998736871,0.4693558379867570264063307109673406990638469017673717332,0.5876404035069115929588769276370004112961084770383468623,0.6944872631866827800506898357634480542345339036669482624,0.7878168059792081620042779554070216716830997276399539686,0.8658125777203001365364256370194363601292008615628592594,0.9269567721871740005206929392577073762080866643764398560,0.9700604978354287271239509867648073554650240378494086002,0.9942945854823992920730314211606304914702384421809622239]
 GW=[0.1392518728556319933754102483422124328168763107064947324,0.1365414983460151713525738312315864372226784129258631369,0.1311735047870623707329649925275617655299242077633751237,0.1232523768105124242855609861516278694842522281745915045,0.1129322960805392183934006074294661393449875025440209618,0.1004141444428809649320788378231582691303621324632206075,0.08594160621706772741444368138362228877136415072133258517,0.06979646842452048809496141892957713657911033551191498072,0.05229333515268328594031205129453838027100912570668796734,0.03377490158481415479330224687771066902489259500764463943,0.01462799529827220068499109808649927735891688330195349297]
 for (lo,hi),x in zip(B,GN):
  assert max(abs(lo-F(x)),abs(hi-F(x)))<F(4,10**15)
 for (lo,hi),x in zip(W,GW):
  assert max(abs(F(lo,D)-F(x)),abs(F(hi,D)-F(x)))<F(1,10**16)
 print('Verified actual integrator node/weight constants')
 
step1()

def step2():
 from fractions import Fraction as F
 eps=F(1,100)
 da=2*eps+eps**2
 db=da*(1+eps)+eps
 dw=2*(da+db)+da**2+db**2
 ds=F(54,1000); assert dw/(1+F(94,100))<ds
 # sqrt(w) principal, Re>=sqrt(Re w)>=sqrt(1-dw)>.94.
 assert 1-dw>F(94,100)**2
 c0,c1=F(2679,10000),F(268,1000)
 assert (2-c0)**2>3 and (2-c1)**2<3
 assert (F(517,1000)**2<c0) and (F(518,1000)**2>c1)
 dz=(da+db)/(F(517,1000)*F(194,100))+ds/F(194,100)
 assert dz<F(8,100)
 dU=2*eps+da*(1+(1+eps)**2)+db*0+(2+eps)*eps
 assert dU<F(83,1000)
 tvar=dU/F(267,100)+4*ds/(F(267,100)*F(273,100))
 p0=(F(142,100)/F(517,1000)+4/F(273,100))/2
 pvar=(eps/F(517,1000)+tvar+p0*ds)/F(194,100)
 assert p0<F(211,100) and pvar<F(103,1000)
 # Bound gradient of a(ζ) on |ζ|<=1, and hence |p_real|>=.4.
 assert F(518,1000)*(2/(1-c1)+4*c1/(1-c1)**2)<F(5,2)
 pabs=F(4,10)-F(103,1000)
 assert pabs>F(29,100)
 assert F(1)-2*F(8,100)-F(8,100)**2>F(83,100)
 assert 1-c1**4*F(108,100)**4>F(99,100)
 assert F(98,100)**4+F(1,13)<1
 # |H'| <= 1/sqrt((1-.98^4)(1-.268^4*.98^4)) <3.7.
 assert (1-F(98,100)**4)*(1-c1**4*F(98,100)**4)>F(10,37)**2
 H0=F(8,100)*F(37,10)
 G0=c1*F(98,100)**2*H0
 T0=F(98,100)*H0
 assert (H0+G0)/F(416,100)<F(12,100)
 assert 2*F(518,1000)*T0/F(416,100)<F(12,100)
 # Near |ζ|>.90, cos(.23)+sin(.23)>sqrt(2)*(1-c*.9²)/(2 sqrt(c)*.9), conservative Taylor.
 a=F(23,100)
 cs=1-a*a/2+a-a**3/6
 assert cs>F(1415,1000)*(1-c0*F(9,10)**2)/(2*F(517,1000)*F(9,10))
 assert F(1,100)+a*a<F(252,1000)**2
 assert F(252,1000)+F(8,100)<F(1,3)
 # Branch chart dsqrt bound: |p|>=.297 and Re(-p/ζ0)>=-.103, so cos half>.57;
 # real counterpart has nonnegative real part and cosine>=.7.
 assert (1-F(103,297))/2>F(57,100)**2
 sqrt_denom=F(54,100)*F(57,100)+F(63,100)*F(7,10)
 du=F(103,1000)/sqrt_denom+eps*F(149,100)
 # Holomorphic corner bounds from V for |δ|<=1/3, sharper than radius .5.
 dv=4*(1-F(1,6))*(1-F(1,3)/F(1414,1000))**2*(1-c1**4*F(4,3)**4)
 assert dv>F(1,1)
 H1=2*du
 G1=c1*F(4,3)**2*H1
 T1=F(4,3)*H1
 assert (H1+G1)/F(416,100)<F(12,100)
 assert 2*F(518,1000)*T1/F(416,100)<F(12,100)
 # Fourier growth: 2*pi*18*.12<14 and e^14<2^21, even loose M=1e9 per summed coefficient.
 assert 2*F(22,7)*18*F(12,100)<14
 assert F(11,4)**14<2**21
 n,m=22,128
 q=F(1,2*m)/eps
 M=10**9
 err=4*M*q**(2*n)/(1-q)
 print('elementary tube and analytic cubature slack:',float(err),'for 22-node GL ×128 panels per coordinate')
 
 assert F(11,4)**16 < 2**24
 assert 2*F(22,7)*21*F(12,100)<16
 assert 4*err < F(3,10**8)
 print('larger D analytic quadrature bound',float(4*err))
 
step2()

def step3():
 from fractions import Fraction as F
 def ar(z,n):
  return sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(n))
 a0,a1=sorted([ar(F(1,5),26),ar(F(1,5),27)])
 b0,b1=sorted([ar(F(1,239),8),ar(F(1,239),9)])
 l,u=16*a0-4*b1,16*a1-4*b0
 b=F(float("3.141592653589793"))
 assert b-F(1,10**15)<l<u<b+F(1,10**15)
 print('Machin alternating brackets and binary64 pi-radius certified')
 
step3()
