from fractions import Fraction as F
for R,b,d,g in ((F(1),F(2),F(3),F(4)),(F(2),F(11,5),F(10),F(1)),(F(3),F(5),F(1),F(9))):
    q=(R/b)**3; C=(g+d*q)/(1-q); E=(d+g*q)/(1-q); D=q*(d+g)**2/(1-q)**2
    U,V=D/b,E/b
    def direct(k):
        s=k*b
        return (d*g*(1-q)+(g+d*q)*s)/(d+g*q+(1-q)*s)
    k0,k1,k2=F(0),g/b,2*g/b
    S0,S1,S2=map(direct,(k0,k1,k2))
    assert all(S==C-U/(k+V) for k,S in ((k0,S0),(k1,S1),(k2,S2)))
    a,B=F(9),F(2)
    Y=[B*S/(a+S) for S in (S0,S1,S2)]
    assert [a*y/(B-y) for y in Y]==[S0,S1,S2]
    ratio=(S1-S0)/(S2-S1)*(k2-k1)/(k1-k0)
    assert V==(k2-ratio*k0)/(ratio-1)
    assert U==(S1-S0)*(k0+V)*(k1+V)/(k1-k0)
    assert C==S0+U/(k0+V)
    x=b/R; W=R*V
    assert R*U==(x*(C+x*W)/(1+x**3))**2
    assert d==(x*W-C/x**3)/(1+x**-3) and g==(C-W/x**2)/(1+x**-3)
    assert C*(1-2*x**3)+W*x*(2-x**3)<0
    if R==1:
        assert (C,U,V)==(5,4,2) and [direct(F(k)) for k in (0,1,2)]==[3,F(11,3),4]
        print('radius=2, d=3, g=4; support readings 3, 11/3, 4 recover C,U,V=5,4,2')
print('three exact shell inverses: support pole, core deembedding, physical root and both moduli')
