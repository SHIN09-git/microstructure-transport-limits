#!/usr/bin/env python3
from fractions import Fraction as F
from pathlib import Path
from itertools import combinations, product
import argparse, runpy
import numpy as np
P=Path(__file__).resolve()
parser=argparse.ArgumentParser()
parser.add_argument('--m3', type=Path, default=P.parents[1]/'evidence/combined-cubic/verify.py')
m3=runpy.run_path(str(parser.parse_args().m3))
w=F(1,10**20);r=w; dmax=15*w+24*r*r; beta_max=2*dmax
assert w<F(1,100) and 3*w>2*w and dmax<F(1,4)
bh,bl=F(1,4),F(3,4)
td=lambda x,y:min((x-y)%1,(y-x)%1)
assert td(bh,bl)>2*r
assert all(td(b,p)>r+w for b,p in product((bh,bl),(F(0),3*w)))
print('screen thickness',w,'metric mincut high and low, all axes',4*r*r,'changed volume fraction upper',beta_max)
# Period-four pair identical to the prior sharp-contact note.
A=np.array([[1,0,0,1],[0,1,0,1],[0,0,1,1],[0,0,0,0]])
B=np.array([[0,1,1,1],[1,0,0,0],[1,0,0,0],[1,0,0,0]])
As=np.stack([A,A,1-A,1-A]); Bs=np.stack([B,B,1-B,1-B])
axes=range(3)
counts=[tuple(As.sum(tuple(j for j in axes if j!=i)).tolist()) for i in axes]
assert counts==[(6,6,10,10),(8,8,8,8),(8,8,8,8)]
assert counts==[tuple(Bs.sum(tuple(j for j in axes if j!=i)).tolist()) for i in axes]
Ts=list(product(range(4),repeat=3))
a=2*As-1;b=2*Bs-1
ar=[np.roll(a,t,axis=(0,1,2)) for t in Ts]
br=[np.roll(b,t,axis=(0,1,2)) for t in Ts]
assert a.sum()==b.sum()==0 and all((a*x).sum()==(b*y).sum() for x,y in zip(ar,br))
assert all((a*x*y).sum()==(b*r0*s0).sum()==0 for (x,r0),(y,s0) in product(zip(ar,br),repeat=2))
print('period-four original exact deck, matched layer counts z,y,x',counts)
for L,rt in [(128,F('27.98')),(256,F('54.83'))]:
    Lshape=[m3['expand'](L,v) for v in m3['build'](L)]
    delta=Lshape[0].astype('int8')-Lshape[1].astype('int8')
    assert np.count_nonzero(delta)==24
    dct={L//32:-4,L//4:4,3*L//4:4,31*L//32:-4}
    for i in range(3):
        prof=delta.sum(tuple(j for j in range(3) if j!=i))
        assert {int(i):int(prof[i]) for i in np.flatnonzero(prof)}==dct
    _,_,Z,C,W,_=m3['geom'](L)
    D=L//2-C-1-F(1,2); dd=L//2-m3['PARAM'][L][3]-F(1,2)
    slope=(D-dd)/(Z-W)
    assert slope in (F(39,8),F(5)) and F(L*L,4)**2*3<2**30 and L*L*(1+slope*slope)<2**22
    a,b=m3['bounds'](L,10**6)
    assert 1/((1/a+beta_max*10**6*2**32)*(b+beta_max*2**24))>rt
    print('M3',L,'D8 upper',F(192,L**3),'profile upper',F(4,L**2),'slope',slope,
          'ratio lower',f'{float(1/((1/a+beta_max*10**6*2**32)*(b+beta_max*2**24))):.12f}', '>',rt)
