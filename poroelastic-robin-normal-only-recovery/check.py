from fractions import Fraction as F
ZD=F(2); ZU=F(5,2); B=ZU-ZD; C=F(3); s=3
def val(K,k,m,H):
    return ZU-B*2*k/(m+k)*(k+H/K)/(m+H/K)
k=F(1); m=F(2); H=F(1)
models=[F(4,9),F(1)]
yy=[val(K,k,m,H) for K in models]
assert yy==[F(229,102),F(41,18)] and yy[0]!=yy[1]
for K,y in zip(models,yy):
    d=(ZU-y)/(B*2*k/(m+k))
    assert H*(1-d)/(d*m-k)==K
for K in models:
    poles=[]
    for k,m in [(F(1),F(2)),(F(11,4),F(13,4))]:
        assert m*m-k*k==C
        h0,h1,h2=F(1),F(2),F(5)
        y0,y1,y2=[val(K,k,m,h) for h in [h0,h1,h2]]
        R=(y0-y1)/(y1-y2)*(h2-h1)/(h1-h0)
        nu=(h2-R*h0)/(R-1)
        assert nu==K*m
        E=(y0-y1)*(h0+nu)*(h1+nu)/(h1-h0)
        D=y0-E/(h0+nu)
        checkB=E*(m+k)/(2*k*K*(m-k))
        assert checkB==B and D+B*2*k/(m+k)==ZU
        poles.append(nu)
    assert (poles[1]**2-poles[0]**2)/(F(11,4)**2-1)==K*K
    assert (poles[0]/K)**2-1==C
    print("recovered kappa,S and two poles:",K,K*C/s,*poles)
print("distinct matched-reference Robin normal impedances at H=1:",*yy)
print("PASS")
