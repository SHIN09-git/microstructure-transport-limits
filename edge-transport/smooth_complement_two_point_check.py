from fractions import Fraction as F
from math import ceil,log,factorial
def logup(x):
    y=F(ceil(100000*log(float(x)))+1,100000)
    assert y>0 and sum(y**j/factorial(j) for j in range(80))>x
    return y
rows=[
[".001",".001",".2",".10",".12",".0005",".01",".0005","12.35"],
[".0002",".00014",".3357",".0588",".07535",".00007",".006",".002","10.05"],
]
for row in rows:
    r,a,ell,t1,t2,rodx,rodz,eta,target=map(F,row)
    flat=1-a-ell-2*t1-2*t2
    c=(F(1,2)-a*r-ell*(1-r)-t1*r-t2*(1-r))/(t1+t2+flat)
    assert 0<r<c<1-r and 0<rodx<a<ell and 0<rodz<F(1,2) and flat>0
    assert a*r+ell*(1-r)+t1*(r+c)+t2*(c+1-r)+flat*c==F(1,2)
    s1=(c-r)/t1;s2=(1-r-c)/t2
    R=a/r+ell/(1-r)+flat/c+2*(1+s1*s1/12)/s1*logup(c/r)+2*(1+s2*s2/12)/s2*logup((1-r)/c)
    strong=(1-2*rodz)/R;weak=(eta+(1-eta)*r)/ell
    ratio=strong/weak
    assert ratio>target
    Cx=r*(1-2*rodz);Cy=2*rodx*rodz;Cz=F(1,2)-r*rodx
    assert Cx>0 and Cy>0 and Cz>0
    print("plateau width",c,"cuts",Cx,Cy,Cz,"contrast",1/eta)
    print("sharp paired-rod x lower",float(strong),"and complementary x upper",float(weak),"ratio",float(ratio))
