import csv, io, sys, hashlib, urllib.request
from pathlib import Path
from fractions import Fraction as F
from bisect import bisect_right
BASE='https://raw.githubusercontent.com/cx26/formation-analysis/2bc23139f1da21a8472328cbbddb6ea195ec771f/data/dvf_data/'
IDS={'ne_cycle_020224.csv':'69fee6fbfc2ea244864be5268734249a9881de7c','pe_cycle_1.csv':'e15269afa0494665e45dd53880eedda2af39a4b7','full_C_20_106.csv':'b9b9a9fc4bd80c9c506175129b02de24ad195dc8','full_C_20_169.csv':'df5e0686d79b72abc4cdfa941d69b9111e0da4f3'}
def read(n):
    if 'RAW_FILES' in globals(): raw=RAW_FILES[n]
    elif len(sys.argv)==2: raw=(Path(sys.argv[1])/n).read_bytes()
    else:
        with urllib.request.urlopen(BASE+n,timeout=30) as resp: raw=resp.read()
    assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest()==IDS[n], n
    return list(csv.DictReader(io.StringIO(raw.decode('utf-8'))))
def pchip(xy):
    xy=sorted(xy)
    x,y=zip(*xy); h=[b-a for a,b in zip(x,x[1:])]
    m=[(b-a)/w for a,b,w in zip(y,y[1:],h)]
    def sign(x): return (x>0)-(x<0)
    def end(h0,h1,m0,m1):
        d=((2*h0+h1)*m0-h0*m1)/(h0+h1)
        if sign(d)!=sign(m0): return F(0)
        if sign(m0)!=sign(m1) and abs(d)>3*abs(m0): return 3*m0
        return d
    D=[end(h[0],h[1],m[0],m[1])]
    for i in range(1,len(x)-1):
        a,b=m[i-1],m[i]
        if a*b<=0: D.append(F(0)); continue
        w1,w2=2*h[i]+h[i-1],h[i]+2*h[i-1]
        D.append((w1+w2)/(w1/a+w2/b))
    D.append(end(h[-1],h[-2],m[-1],m[-2]))
    def eval_at(q,derivative=False):
        assert x[0]<=q<=x[-1]
        i=min(len(h)-1,bisect_right(x,q)-1); z=(q-x[i])/h[i]
        if derivative:
            return ((6*z*z-6*z)*y[i]+(-6*z*z+6*z)*y[i+1])/h[i]+(3*z*z-4*z+1)*D[i]+(3*z*z-2*z)*D[i+1]
        return (2*z**3-3*z*z+1)*y[i]+(z**3-2*z*z+z)*h[i]*D[i]+(-2*z**3+3*z*z)*y[i+1]+(z**3-z*z)*h[i]*D[i+1]
    return eval_at
def ref(n,positive):
    xy=[]
    for r in read(n):
        x=F(r['SOC_aligned'])/100
        xy.append((1-x if positive else x,F(r['Voltage_aligned'])))
    return pchip(xy)
un=ref('ne_cycle_020224.csv',False); up=ref('pe_cycle_1.csv',True)
cases=(('106',27,'0.40','15.0',[
('0.00846793','0.13145988','0.06780975','0.06407202','-0.00183248','-0.04724084'),
('0.06494738','0.18770794','0.07265844','0.06883833','-0.00185114','-0.03497618')]),
('169',25,'0.21','14.5',[
('0.01399957','0.09598587','0.03061236','0.06837409','-0.00192304','-0.05309784'),
('0.07092902','0.15213007','0.03262943','0.07004673','-0.00204481','-0.04752063')]))

def measured(cell):
    dat=[(F(r['discharge_capacity']),F(r['voltage'])) for r in read('full_C_20_'+cell+'.csv')]
    top=max(q for q,v in dat); span=top-min(q for q,v in dat)
    return [((top-q)/span,v) for q,v in dat]
def partitions(data,n,centers):
    groups=[]
    for i,c in enumerate(centers):
        s=n//len(centers)+(i<n%len(centers))
        ix=sorted(range(len(data)),key=lambda j:(abs(data[j][0]-c),j))[:s]
        groups.append(sorted([data[j] for j in ix]))
    assert len(set(q for g in groups for q,v in g))==n
    return groups
def predict(t,q):
    a,b,c,d=q
    return up((1-t)*(1-c)+t*d)-un((1-t)*a+t*(1-b))
def jac(t,q):
    a,b,c,d=q
    U=un((1-t)*a+t*(1-b),True); W=up((1-t)*(1-c)+t*d,True)
    return (-(1-t)*U,t*U,-(1-t)*W,t*W)
def centered(x,y):
    n=len(x); xx=sum(x)/n
    zz=[t-xx for t in x]
    yy=sum(y)/n; b=sum(a*v for a,v in zip(zz,y))/sum(a*a for a in zz)
    return [v-yy-b*a for a,v in zip(zz,y)]
def gram(gs,q):
    cols=[[] for _ in range(4)]
    for g in gs:
        x=[t for t,v in g]
        rows=[jac(t,q) for t in x]
        for i,y in enumerate(zip(*rows)): cols[i]+=centered(x,list(y))
    return [[sum(a*b for a,b in zip(v,w))/len(v) for w in cols] for v in cols]
def positive_above(G,s):
    A=[[z-(s*s if i==j else 0) for j,z in enumerate(row)] for i,row in enumerate(G)]
    for i in range(4):
        p=A[i][i]
        if p<=0: return False
        for j in range(i+1,4):
            for k in range(i+1,4):
                A[j][k]-=A[j][i]*A[i][k]/p
    return True
def minerr(x,y):
    # Intersection of all feasible slopes over pair differences.
    pairs=[((y[j]-y[i])/(x[j]-x[i]),1/(x[j]-x[i])) for i in range(len(x)) for j in range(i+1,len(x))]
    return max(abs(s-t)/(2*(v+w)) for i,(s,v) in enumerate(pairs) for t,w in pairs[i:])
def residual(groups,q):
    return max(minerr([t for t,v in g],[predict(t,q)-v for t,v in g]) for g in groups)
for i,(cell,n,tol,lower,alts) in enumerate(cases):
    data=measured(cell)
    q,alt=[list(map(F,k[:4])) for k in alts]
    one=partitions(data,n,[F('.5')]); two=partitions(data,n,[F('.25'),F('.75')])
    four=partitions(data,n,list(map(F,('.2','.4','.6','.8'))))
    upper=[F('.0027'),F('.0023')][i]; factor=[F('.019'),F('.017')][i]
    assert not positive_above(gram(one,q),upper)
    assert positive_above(gram(two,q),factor)
    central=[1000*residual(one,k) for k in (q,alt)]
    split=[1000*residual(two,k) for k in (q,alt)]
    fixed=[1000*residual(four,k) for k in (q,alt)]
    fourlo=[F('.017'),F('.016')][i]
    assert positive_above(gram(four,q),fourlo)
    assert max(central)<F(tol) and split[0]<F('.40')<split[1] and max(fixed)<F('.40')
    print(f'{cell}, same {n} rows: central sigma <= {float(upper):.4f}, two-window sigma > {float(factor):.4f}; four-window sigma > {float(fourlo):.4f}')
    for label,r in [('central',central),('two-window',split),('four-window',fixed)]:
        print(f'  {label} optimal affine residuals {float(r[0]):.6f}, {float(r[1]):.6f} mV')
