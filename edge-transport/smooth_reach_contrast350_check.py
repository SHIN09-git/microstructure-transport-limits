#!/usr/bin/env python3
from fractions import Fraction as F
from math import log,ceil,factorial
from itertools import product

scale=10**11
def ints(s):return [F(int(v),scale) for v in s.split()]
fs=ints("33000000 44917103 61137762 83216095 113267451 154171083 209846013 285626513 388773196 529168656 720264332 980369306 1334404515 1816290450 2472197121 3364967650 4580139336 6234139083 8485438380 11549736625 15720627521 21397728594 29124968987 39642703886 53958648748 73444429601 99967000000")
L=ints("3449038 4698930 6403944 8731675 11912921 16267167 22239296 30452903 41793262 57534003 79544657 110642188 155224351 220497369 319060803 475035336 741063848 1257938392 2565388272 9246057128 6550546106 3266618790 2364612501 1963345849 1745153842 2228787428")
Us=ints("0 55233 82450 119534 170084 239026 333119 461666 637521 878540 1209714 1666374 2299164 3182048 4425880 6202876 8794333 12694020 18867268 29559653 51985155 136058931 198716485 231792264 257289708 279622574 298882652 328942042 50000000000")
r=fs[0]; a=F('.00014'); l=F('.33'); δ=F('.000025'); p=F('.000024'); epsi=p/4; sigma=r/8
T=(1-a-l)/2
M=(F(1,2)-a*r-l*(1-r))/2
ms=[(x+y)/2 for x,y in zip(fs,fs[1:])]
eT=T-sum(L); eM=M-sum(v*w for v,w in zip(ms,L))
i,j=19,25 # enforce exact length and volume after rounding discovery data
Di=(eM-ms[j]*eT)/(ms[i]-ms[j]); Dj=eT-Di
L[i]+=Di; L[j]+=Dj
assert max(abs(Di),abs(Dj))<F(1,10**8)
assert fs[-1]==1-r and sum(L)==T and sum(x*y for x,y in zip(ms,L))==M
assert len(Us)==len(L)+3 and Us[0]==0 and Us[-1]==F(1,2)
S=[(v-u)/l0 for u,v,l0 in zip(fs,fs[1:],L)]
assert min(S)>0 and max(S)<12

def logup(x):
    y=F(ceil(1000000*log(float(x)))+1,1000000)
    assert sum(y**i/factorial(i) for i in range(40))>x
    return y
R=a/r+l/(1-r)
for f0,f1,dt,b in zip(fs,fs[1:],L,S):
    R+=2*(1+b*b/12)/b*logup(f1/f0)
Alo=(1-4*(p+3*epsi))/R
TV=2*(abs(S[0])+sum(abs(v-u) for u,v in zip(S,S[1:]))+abs(S[-1]))
Mdiff=TV*δ*δ/2+8*(p+3*epsi)**2
assert p+3*epsi+epsi/4<a/2-δ and 3*epsi/2<r/2-sigma
assert max(12/δ,2/sigma,4/p+2/epsi)==500000

def add(*A):
    return [sum(v[i] if i<len(v) else 0 for v in A) for i in range(max(map(len,A)))]
def sc(f,A):return [f*x for x in A]
def mul(A,B):
    out=[F(0)]*(len(A)+len(B)-1)
    for i,j in product(range(len(A)),range(len(B))):
        out[i+j]+=A[i]*B[j]
    return out
def sq(A):return mul(A,A)
def val(A,t):return sum(v*t**i for i,v in enumerate(A))
def integrate(A,L):return sum(v*L**(i+1)/(i+1) for i,v in enumerate(A))
fns=[r]+fs+[1-r]
lns=[a/2]+L+[l/2]
qD=F(4,5) # extends the affine collar across the entire low side
PHi=F(0); PLo=F(0); Gmax=F(0); x=F(0)
for i,dt in enumerate(lns):
    U0,U1=Us[i:i+2]; f0,f1=fns[i:i+2]
    b=(f1-f0)/dt; v=(U1-U0)/dt
    f=[f0,b]; h=[1-f0,-b]; q=sc(F(1,2),f)
    Phi=[x-U0,1-v]
    CC=sc(1/qD,Phi)
    AA=add([v],sc(b/2,CC))
    BB=(1-v)/qD
    # The weak phase consists of base high strip's complement,
    # so integrate its conductive and insulating pieces separately.
    assert max(f0,f1)/2<qD
    PHi+=2*integrate(sc(v*v,h),dt)
    ELo=add(sc(2,mul(add(sq(AA),sq(CC)),q)),sc(2*BB,mul(AA,sq(q))),sc(F(2,3)*BB*BB,mul(q,sq(q))))
    PLo+=2*integrate(ELo,dt)
    for t in (0,dt):
        c0=val(CC,t)
        for s in (0,val(q,t)):
            Gmax=max(Gmax,(val(AA,t)+BB*s)**2+c0*c0,v*v)
    x+=dt
assert x==F(1,2)
η=F(1,350)
Bup=PHi+η*PLo+Gmax*Mdiff
QL=Alo/Bup
assert QL>F('10.10')
print('rounded exact profiles: r',r,'l',l,'total variation f prime',f'{float(TV):.12f}',
      'patch/volume allowance',f'{float(Mdiff):.12g}','max weak field squared',f'{float(Gmax):.12f}')
print('contrast',1/η,'A lower',f'{float(Alo):.12f}','B sharp primal',f'{float(PHi+η*PLo):.12f}',
      'B after whole-domain allowance upper',f'{float(Bup):.12f}','certified ratio lower',f'{float(QL):.12f}')

for c0,goal in [(346,F('10.0002')),(500,F('13.66'))]:
    B0=PHi+PLo/c0+Gmax*Mdiff
    assert Alo/B0>goal
    print('additional amplitude contrast',c0,'same geometry, same two fields',
          'ratio lower',f'{float(Alo/B0):.12f}','>',goal)
