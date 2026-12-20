from fractions import Fraction as F
P=[F(1,4),F(1),F(4),F(16),F(64),F(256)]
X=[F(14,100),F(35,100),F(64,100),F(86,100)]
W=[F(20,100),F(30,100),F(35,100),F(15,100)]
eps=F(1,1000)
def ker(p,x):return 1/(1+p*x*x)
b=[sum(w*ker(p,x) for w,x in zip(W,X)) for p in P]
# Rows scale intercept and six dual weights by 10^7.
DUAL={
('mean',-1):[-29946398,22190285,3590566,1725608,1575137,0,864801],
('mean',1):[32341500,-26750840,-542818,-3068959,-707156,-911950,0],
('cdf',-1):[-6486258,0,17563068,0,-48642662,36793713,0],
('cdf',1):[-20070256,0,42521648,0,-24288465,15480710,0]}
WIT={
('mean',1):[(135,1729734),(295,2193438),(296,183731),(604,3658094),(605,1233245),(1000,1001758)],
('mean',-1):[(0,1755),(129,1634454),(316,1998329),(317,1305892),(706,4630432),(707,429138)],
('cdf',1):[(147,1232324),(148,1195912),(500,6089608),(1000,1482156)],
('cdf',-1):[(147,746670),(148,1688690),(501,6091699),(1000,1472941)]}
def cap(label,sign):
    z,*d=[F(k,10**7) for k in DUAL[label,sign]]
    h=F(1,4096)
    second=sum(abs(c)*4*p for c,p in zip(d,P))
    adjust=F(0)
    for i in range(2048):
        x=(2*i+1)*h
        f=sign*(x if label=='mean' else int(i<1024))
        slope=sign if label=='mean' else 0
        v=z+sum(c*ker(p,x) for c,p in zip(d,P))
        dv=sum(-2*c*p*x*ker(p,x)**2 for c,p in zip(d,P))
        adjust=max(adjust,f-v+h*abs(slope-dv)+second*h*h/2)
    return z+adjust+sum(c*t+abs(c)*eps for c,t in zip(d,b))
def val(label,sign):
    x,w=zip(*[(F(i,1000),F(n,10**7)) for i,n in WIT[label,sign]])
    assert sum(w)==1 and all(t>=0 for t in w)
    assert all(abs(sum(t*ker(p,j) for j,t in zip(x,w))-bi)<=eps for p,bi in zip(P,b))
    return sum(t*(j if label=='mean' else int(j<=F(1,2))) for j,t in zip(x,w))
def fmt(x,upper):
    scale=100000
    y=x*scale
    n= -((-y.numerator)//y.denominator) if upper else y.numerator//y.denominator
    return f'{n//scale}.{n%scale:05d}'
for lab in ['mean','cdf']:
    lo=-cap(lab,-1);hi=cap(lab,1)
    l=val(lab,-1);r=val(lab,1)
    assert lo<=l<=r<=hi and max(l-lo,hi-r)<F(1,200)
    print(lab,'certified outer:',fmt(lo,False),fmt(hi,True),'inner witnessed:',fmt(l,True),fmt(r,False))
print('continuous polynomial-free dual enclosure and atomic feasibility: PASS')
