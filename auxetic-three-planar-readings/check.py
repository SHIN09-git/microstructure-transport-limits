from fractions import Fraction as F
for d in [F(1,20),F(1,100),F(1,1000)]:
    Cp=1-d+d/4
    Cy=d/4
    bp=(1-d)/2
    C=2*d*Cp/(2-d); D=2*d*Cy/(2-d); b=d*bp/(1-d)
    assert C>0 and D>0 and b*b<C
    for p in [F(1,2),F(-1)]:
        c= C*p*p+D*(1-p*p)
        r=(2*c+2*b*p)/(1+2*b*p+c)
        assert r<=d
    r=(2*C+2*b)/(1+2*b+C)
    assert r<=3*d
    print(d,"bisector ratio",float(r/d))
for u in [F(1,2),F(3,4),F(1)]:
    A=(1-u)*(u+F(1,2))
    B=u*u+F(3,2)*u-F(1,2)
    det=A*B-(1-u*u)*(u-F(1,2))**2
    assert det==(1-u)*(4*u*u+2*u-1)/2>=0
d=F(1,10000)
assert 2*d/(1+d)<F(1,1000)
assert 2*F(1,2)/(1+F(1,2))==F(2,3)
print("determinant and antipodal-blindness checks pass")
