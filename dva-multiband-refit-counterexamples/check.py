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
    def eval_at(q):
        assert x[0]<=q<=x[-1]
        i=min(len(h)-1,bisect_right(x,q)-1); z=(q-x[i])/h[i]
        return (2*z**3-3*z*z+1)*y[i]+(z**3-2*z*z+z)*h[i]*D[i]+(-2*z**3+3*z*z)*y[i+1]+(z**3-z*z)*h[i]*D[i+1]
    return eval_at
def ref(n,positive):
    xy=[]
    for r in read(n):
        x=F(r['SOC_aligned'])/100
        xy.append((1-x if positive else x,F(r['Voltage_aligned'])))
    return pchip(xy)
un=ref('ne_cycle_020224.csv',False); up=ref('pe_cycle_1.csv',True)

cases=[
    ('106',27,F(38),[
      ('0.04996298','0.27365887','0.07789817','0.04645609','-0.00054571','0.06','-0.003','-0.03916404'),
      ('0.04330644','0.01820692','0.01018217','0.04937506','-0.00144640','-0.00480055','-0.003','-0.06')]),
    ('169',25,F(34),[
      ('0.05150146','0.20598303','0.04829584','0.06550184','-0.003','0.05679804','0.00125106','-0.06'),
      ('0','0','0.02337509','0.07411074','-0.00043681','-0.03680840','0.00128661','0.00193084')])]
for cell,n,lower,alternatives in cases:
    dat=[(F(r['discharge_capacity']),F(r['voltage'])) for r in read('full_C_20_'+cell+'.csv')]
    top=max(q for q,v in dat); span=top-min(q for q,v in dat)
    data=[((top-q)/span,v) for q,v in dat]
    groups=[]
    for j,t0 in enumerate((F(1,4),F(3,4))):
        ii=sorted(range(len(data)),key=lambda i:(abs(data[i][0]-t0),i))[:n//2+(j<n%2)]
        groups.append((t0,[data[i] for i in ii]))
    caps=[]; errs=[]
    for params in alternatives:
        a,b,c,d,*drift=map(F,params)
        assert 0<=a<1-b<=1 and 0<d<1-c<1
        res=[]
        for j,(t0,samples) in enumerate(groups):
            o,s=drift[2*j:2*j+2]
            assert abs(o)<=F('.003') and abs(s)<=F('.06')
            for t,v in samples:
                pred=up((1-t)*(1-c)+t*d)-un((1-t)*a+t*(1-b))+o+s*(t-t0)
                res.append(abs(pred-v)*1000)
        err=max(res)
        assert err<F('.405')
        errs.append(err)
        caps.append(1000*span/(1-a-b))
    ratio=100*(max(caps)/min(caps)-1)
    assert ratio>lower
    print(f'{cell}: {n} two-window readings; max residuals {float(errs[0]):.6f}, {float(errs[1]):.6f} mV; refitted capacity ratio gap {float(ratio):.6f}%')
