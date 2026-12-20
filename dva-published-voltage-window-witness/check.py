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
cases=(('106',27,'0.40','15.0',[
('0.00846793','0.13145988','0.06780975','0.06407202','-0.00183248','-0.04724084'),
('0.06494738','0.18770794','0.07265844','0.06883833','-0.00185114','-0.03497618')]),
('169',25,'0.21','14.5',[
('0.01399957','0.09598587','0.03061236','0.06837409','-0.00192304','-0.05309784'),
('0.07092902','0.15213007','0.03262943','0.07004673','-0.00204481','-0.04752063')]))
for cell,n,tol,lower,alts in cases:
    dat=[(F(r['discharge_capacity']),F(r['voltage'])) for r in read('full_C_20_'+cell+'.csv')]
    top=max(q for q,v in dat); span=top-min(q for q,v in dat)
    assert F('.25')<span<F('.27')
    samples=[((top-q)/span,v) for q,v in dat if F('.45')<=(top-q)/span<=F('.55')]
    assert len(samples)==n
    Pn=[]; errors=[]
    for params in alts:
        a,b,c,d,o,s=map(F,params)
        assert 0<a<1-b<1 and 0<d<1-c<1
        assert abs(o)<F('.0021') and abs(s)<F('.054')
        Pn.append(1000*span/(1-a-b))
        def f(t): return up((1-t)*(1-c)+t*d)-un((1-t)*a+t*(1-b))+o+s*(t-F(1,2))
        e=1000*max(abs(f(t)-v) for t,v in samples)
        assert e<F(tol)
        errors.append(e)
    ratio=100*(Pn[1]/Pn[0]-1)
    assert ratio>F(lower)
    print(f'{cell}: {n} original rows; max residuals {float(errors[0]):.6f}, {float(errors[1]):.6f} mV; capacity proxy increase {float(ratio):.6f}%')
