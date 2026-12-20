import sympy as s
z,e,m,q,r=s.symbols('z e m q r',nonzero=True)
x=(z+1/z)/2
c=s.symbols('c')
h=c+q*c**2+r*c**3
def read(rate):
    p=s.expand(h.subs(c,m+e*rate*x))
    return p.coeff(z,0),2*p.coeff(z,1)
Y0,a0=read(1)
YT,aT=read(s.Symbol('d'))
start=s.expand(YT-Y0).coeff(e,2)
den=s.expand(aT**2-a0**2).coeff(e,2)
assert s.simplify(start/den-s.diff(h,c,2).subs(c,m)/(4*s.diff(h,c).subs(c,m)**2))==0
assert (YT-Y0).subs(e,-e)==YT-Y0
print("exact two-snapshot mean-to-amplitude optical calibration ratio: PASS")
