from itertools import product,permutations
import numpy as np
gen=[((0,1,2),(-1,-1,-1),(0,0,0),-1),((1,2,0),(1,1,1),(0,0,0),1),((0,2,1),(-1,-1,1),(1,3,3),-1)]
def mul(a,b):
 p,s,t,g=a;q,z,w,h=b
 return tuple(q[i] for i in p),tuple(s[i]*z[p[i]] for i in range(3)),tuple((s[i]*w[p[i]]+t[i])%4 for i in range(3)),g*h
S={((0,1,2),(1,1,1),(0,0,0),1)}
while True:
 Z=S|{mul(g,a) for g in gen for a in S}
 if Z==S:break
 S=Z
assert len(S)==96
ops=sorted(S)
def covered(n):
 d={}
 for p,s,b,g in ops:
  h=tuple(g*s[i]*n[p[i]] for i in range(3))
  v=tuple((s[i]*(1,0,6)[p[i]]+2*b[i])%8 for i in range(3))
  d.setdefault(h,set()).add(v)
 assert len(d)==24 and {len(x) for x in d.values()}=={4}
 return set(d)
assert not covered((100,73,34)) & covered((100,34,73))

def cyc(k,orig=(1,0,6)):
 d={}
 for p,s,b,g in ops:
  h=[0]*3
  for i in range(3):h[p[i]]=k[i]*s[i]
  z=(sum(k[i]*(s[i]*orig[p[i]]+2*b[i]) for i in range(3)))%8
  a=d.setdefault(tuple(h),[0]*4)
  a[z%4]+=g*(1 if z<4 else -1)
 return {k:a for k,a in d.items() if any(a)}
# Array balls: a single uniform Euclidean radius for every node in the wrapped array.
# Core accepts binary64 with round-to-nearest and finite intermediate results.
import numpy as np
U=2.**-46
def up(x): return float(np.nextafter(x*(1+U)+1e-300,np.inf))
def n1(x): 
 r=np.max(np.abs(np.real(x))+np.abs(np.imag(x)),initial=0.)
 return up(r)
def nx(x):
 return float(np.min(np.maximum(np.abs(np.real(x)),np.abs(np.imag(x))),initial=np.inf))
class Ball:
 def __init__(self,m,r=0.):self.m=np.asarray(m,dtype=np.complex128 if np.iscomplexobj(m) else np.float64); self.r=r
 def __neg__(a):return Ball(-a.m,a.r)
 def __add__(a,b):
  b=ball(b); q=a.m+b.m
  return Ball(q,up(a.r+b.r+U*(n1(a.m)+n1(b.m))))
 __radd__=__add__
 def __sub__(a,b):return a+-ball(b)
 def __rsub__(a,b):return ball(b)+-a
 def __mul__(a,b):
  b=ball(b); q=a.m*b.m; x,y=n1(a.m),n1(b.m)
  return Ball(q,up(x*b.r+y*a.r+a.r*b.r+U*x*y))
 __rmul__=__mul__
 def __truediv__(a,b):
  b=ball(b); q=a.m/b.m
  lo=nx(b.m)-b.r
  assert lo>0
  lo=lo*(1-U)
  w=Ball(q)*Ball(b.m)-Ball(a.m)
  return Ball(q,up((n1(w.m)+w.r+a.r+n1(q)*b.r)/lo))
 def __rtruediv__(a,b):return ball(b)/a
 def __getitem__(a,i):return Ball(a.m[i],a.r)
 def sqrt(a):
  q=np.sqrt(a.m.astype(np.complex128)); lo=np.min(np.real(q),initial=np.inf)
  assert lo>0
  residual=Ball(q)*Ball(q)-Ball(a.m)
  return Ball(q,up((n1(residual.m)+residual.r+a.r)/lo))
 def abs(a):
  q=np.hypot(np.real(a.m),np.imag(a.m)); lo=float(np.min(q,initial=np.inf))
  assert lo>0
  re,im=Ball(a.m.real),Ball(a.m.imag)
  b=re*re+im*im-Ball(q)*Ball(q)
  return Ball(q,up(a.r+(n1(b.m)+b.r)/lo))
 def real(a):return Ball(np.real(a.m),a.r)
 def imag(a):return Ball(np.imag(a.m),a.r)
 def conj(a):return Ball(np.conj(a.m),a.r)
def ball(x):
 return x if isinstance(x,Ball) else Ball(x,0)
def pol(x,c):
 y=c[-1]
 for z in c[-2::-1]:y=y*x+z
 return y

R,O,block=128,22,48
# For rigorous target use previously produced exact outward bracket input (O==22 only).
# Values transcribed from rational roots/weight enclosures; decimal-to-binary error charged separately.
GN=[0.06973927331972222121384179611773431749129894749450464531,0.2078604266882212854788465339194951926905514764942761730,0.3419358208920842251581474204285559739761716536998736871,0.4693558379867570264063307109673406990638469017673717332,0.5876404035069115929588769276370004112961084770383468623,0.6944872631866827800506898357634480542345339036669482624,0.7878168059792081620042779554070216716830997276399539686,0.8658125777203001365364256370194363601292008615628592594,0.9269567721871740005206929392577073762080866643764398560,0.9700604978354287271239509867648073554650240378494086002,0.9942945854823992920730314211606304914702384421809622239]
GW=[0.1392518728556319933754102483422124328168763107064947324,0.1365414983460151713525738312315864372226784129258631369,0.1311735047870623707329649925275617655299242077633751237,0.1232523768105124242855609861516278694842522281745915045,0.1129322960805392183934006074294661393449875025440209618,0.1004141444428809649320788378231582691303621324632206075,0.08594160621706772741444368138362228877136415072133258517,0.06979646842452048809496141892957713657911033551191498072,0.05229333515268328594031205129453838027100912570668796734,0.03377490158481415479330224687771066902489259500764463943,0.01462799529827220068499109808649927735891688330195349297]
if O==22:
 gg=np.array([-x for x in GN[::-1]]+GN); wg=np.array(GW[::-1]+GW)
else:
 from scipy.special import roots_legendre
 gg,wg=roots_legendre(O)
g=Ball(gg,4e-15)
u=(Ball(np.arange(R)[:,None])+(1+g[None,:])/2)/R; u=Ball(u.m.flatten(),u.r)
w=wg/(2*R);w=np.tile(w,R)
c=(2-Ball(3).sqrt()).real(); scroot=Ball(2).sqrt().real()/2
rot=(1+1j)*scroot; sc=(1+1j)*scroot
radc=c.sqrt().real()
H1=Ball(1.3121582418139495,1.4e-12);T1=Ball(.7864132466297338,1.4e-12)
I2=Ball(.5999993349446541,1.4e-12);G1=-c*I2;Lp=8*scroot*(H1+G1)
J=52
cc=[Ball(1)]
for i in range(1,J):cc.append(cc[-1]*(2*i-1)/(2*i))
cp=[Ball(1)];c4=c*c*c*c
for i in range(1,J):cp.append(cp[-1]*c4)
aa=[sum(cc[k]*cc[j-k]*cp[k] for k in range(j+1)) for j in range(J)]
AH=[aa[j]/(4*j+1) for j in range(J)]
AG=[aa[j]/(4*j+3) for j in range(J)]
AT=[aa[j]/(4*j+2) for j in range(J)]
Q1=[4,-6,4,-1];Q2=[1-c4,4*c4,-6*c4,4*c4,-c4]
Q=[sum(Q1[i]*Q2[j-i] for i in range(len(Q1)) if 0<=j-i<len(Q2)) for j in range(8)]
V=[1/Q[0].sqrt().real()]
for i in range(1,40): V.append(-sum((2*i-j)*Q[j]*V[i-j] for j in range(1,min(i,7)+1))/(2*i*Q[0]))
B1=[1,-2,1];B2=[1,-1]
GP=[-c*sum(B1[j]*V[i-j] for j in range(3) if 0<=i-j<len(V)) for i in range(len(V)+2)]
TP=[sum(B2[j]*V[i-j] for j in range(2) if 0<=i-j<len(V)) for i in range(len(V)+1)]
VH=[v/(i+.5) for i,v in enumerate(V)]; VG=[v/(i+.5) for i,v in enumerate(GP)]; VT=[v/(i+.5) for i,v in enumerate(TP)]
pi=Ball(3.141592653589793,1e-15)

def trig(x):
 z=2*pi*x
 assert n1(z.m)+z.r<2.12
 cc=Ball(1);ss=z;C=cc;S=ss;zz=-z*z
 for i in range(1,14):
  cc=cc*zz/((2*i)*(2*i-1)); ss=ss*zz/((2*i)*(2*i+1));C=C+cc;S=S+ss
 C.r=up(C.r+1e-13);S.r=up(S.r+1e-13)
 cs=[Ball(1),C];sn=[Ball(0),S]
 for i in range(6):
  cos=cs[-1]*C-sn[-1]*S; sin=sn[-1]*C+cs[-1]*S
  cs.append(cos);sn.append(sin)
 return sn,cs
# Exact association tan(theta_G)=(H1+G1)/(H1-G1), in same fourfold-axis frame.
tc=(H1+G1)/(H1-G1)
cc=1/(1+tc*tc).sqrt().real()
ph=cc*(1+1j*tc)
Lg=Lp*cc
rs=(1+1j)*scroot
units=[1,complex(rs.m),1j,complex(-scroot.m+1j*scroot.m)]
plans={}
for p in product(range(7),repeat=3):
 if list(p)!=sorted(p,reverse=True) or not (0<sum(v*v for v in p)<26):continue
 c0=cyc(p)
 # cyc stores plus-phase roots; Fourier exponent is minus -> conjugate.
 if c0: plans[p]={h:sum(a*np.conjugate(b) for a,b in zip(v,units)) for h,v in c0.items()}
centers={(1,1,0):12575559,(3,1,0):-1510800,(2,2,2):2885005,(3,2,1):1730989,(3,3,0):455319,(4,1,1):-261395}
assert plans.keys()==centers.keys()
ans={k:0j for k in plans}
area_sum=0; e_area=0.; e_norm=0.; e_trig=0.
def band(r,v,wr,flip=False):
 global area_sum,e_area,e_norm,e_trig
 a=1-r*r*(v if flip else 1);b=1-r*r*(1 if flip else v)
 s=(1+a*a+b*b).sqrt().real()
 U0=-2*(1+v)+r*r*(1+v*v)
 p=(-rot*((v-1j) if flip else (1-1j*v))/radc-U0/(s+Ball(3).sqrt().real()))/(s+1)
 delta=-r*r*p;xi=1-delta
 good=np.abs(xi.m)<.899999
 hh=np.empty(xi.m.shape,complex);gg=hh.copy(); tt=hh.copy()
 a1=xi[good];z4=a1*a1*a1*a1
 h0=a1*pol(z4,AH); g0=-c*a1*a1*a1*pol(z4,AG); t0=a1*a1*pol(z4,AT)
 hh[good]=h0.m;gg[good]=g0.m;tt[good]=t0.m
 z=delta[~good]
 zr=Ball(np.broadcast_to(r.m,xi.m.shape)[~good],r.r)
 sd=zr*(-p[~good]).sqrt()
 h1=H1-sd*pol(z,VH);g1=G1-sd*pol(z,VG);t1=T1-sd*pol(z,VT)
 hh[~good]=h1.m;gg[~good]=g1.m;tt[~good]=t1.m
 h=Ball(hh,up(max(h0.r,h1.r)+1e-11));g=Ball(gg,up(max(g0.r,g1.r)+1e-11));t=Ball(tt,up(max(t0.r,t1.r)+1e-11))
 hor=sc*(ph*h+ph.conj()*g.conj())/Lg
 X=-2*radc*(ph*t).real()/Lg;Y=hor.real();Z=hor.imag()
 wi=xi*xi; S=-p*(1+xi)*(1+wi)
 ff=(1+c*(xi*xi.conj()).real()); c4=c*c*c*c
 area=(2*r*ff*ff/(Lg*Lg*S.abs()*(1-c4*wi*wi).abs()*c*s*(s+1)*(s+1))).real()
 area_sum+=np.sum(wr*area.m)*96
 nrb=[area/s,area*a/s,area*b/s]
 assert max(n1(d.m)+d.r for d in nrb)<2.0
 e_area=max(e_area,area.r);e_norm=max(e_norm,max(d.r for d in nrb))
 nr=[d.m for d in nrb]
 K=5; axes=[]
 for d in (X,Y,Z):
  sn,cs=trig(d)
  e_trig=max(e_trig,max(t.r for t in sn+cs))
  axes.append([cs[abs(k)].m-1j*np.sign(k)*sn[abs(k)].m for k in range(-K,K+1)])
 for key,rows in plans.items():
  out=np.zeros(X.m.shape,complex)
  for (l,m,n),v in rows.items():
   if v: out+=v*(l*nr[0]+m*nr[1]+n*nr[2])*axes[0][l+K]*axes[1][m+K]*axes[2][n+K]
  ans[key]+=np.sum(wr*out)
for start in range(0,len(u.m),block):
 r=u[start:start+block,None];v=u[None,:];wr=w[start:start+block,None]*w[None,:]
 band(r,v,wr,False);band(r,v,wr,True)

print('area',area_sum,'max ball radii area/normal/trig',e_area,e_norm,e_trig)
for k,z in sorted(ans.items(),key=lambda a:sum(s*s for s in a[0])):
 n2=sum(a*a for a in k)
 z=z*1j/(2*np.pi*n2)
 print(k,z)
 assert abs(z.imag-centers[k]/1e8)+abs(z.real) < 7e-9
assert 64*e_norm+1024*e_trig+2e-7+8e-9+7e-9 < 1e-5
from fractions import Fraction as F
pilo=F(3141592653589793,10**15)
def atan_bracket(x,j):
 t=sum(((-1)**k*x**(2*k+1)/F(2*k+1) for k in range(j)),F())
 return sorted((t,t+(-1)**j*x**(2*j+1)/F(2*j+1)))
lo,hi=atan_bracket(F(1,5),20);a,b=atan_bracket(F(1,239),8)
assert pilo < 16*lo-4*b and 16*hi-4*a < pilo+F(1,10**15)
tail=F(1,26)
for k,u in centers.items():
 mult=len(set(permutations(k)))*2**sum(v!=0 for v in k)
 q=abs(F(u,10**8))-F(1,10**5)
 assert q>0
 tail+=mult*4*q*q*(1/F(sum(v*v for v in k))-F(1,26))
upper=tail/(12*pilo*pilo)
assert upper < F(3322,10**6)
print('k/L^2 strictly below 0.003322 (exact rational final comparison)')
