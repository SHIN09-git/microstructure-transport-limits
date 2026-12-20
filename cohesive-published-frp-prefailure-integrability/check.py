from fractions import Fraction as F
A=[('0','0'),('.001','20'),('.0151','20'),('.0181','.6200'),('1.5088','.1568'),('3.0176','0')]
B=[('0','0'),('.0023','45'),('.0477','45'),('.0572','.6975'),('.2529','.1764'),('.5057','0')]
A=[(F(x),F(y)) for x,y in A]; B=[(F(x),F(y)) for x,y in B]
r=F(".04931")
def integral(T):
    W=F(0)
    for (a,p),(b,q) in zip(T,T[1:]):
        if r<=a: break
        d=min(r,b)-a
        W+=p*d+(q-p)*d*d/(2*(b-a))
    return W
def atanbound(q,n=12):
    a=sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(n))
    b=a+F((-1)**n,(2*n+1)*q**(2*n+1))
    return min(a,b),max(a,b)
a,b=atanbound(5); c,d=atanbound(239)
pi_hi=F("3.141593")
assert 16*b-4*c<pi_hi
needed=2*(integral(B)-integral(A))/(pi_hi*r)
available=(58*F("2.0816")+32*45)/90
assert r>F(".0416") and needed>F("23.484") and available<F("17.342")
assert needed-available>F("6.14")
assert (integral(B)-integral(A))-r*pi_hi/2*available>F(".475")
print("mean angular traction needed > 23.484 MPa at 0.04931 mm")
print("mean total-magnitude envelope < 17.342 MPa")
print("unavoidable magnitude excess > 6.14 MPa or two-work error sum > 0.475 N/mm")
print("PASS")
