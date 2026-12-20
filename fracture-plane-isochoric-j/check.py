import sympy as s
z=s.symbols('z',nonzero=True);I=s.I
c=lambda k:(z**k+z**(-k))/2
sn=lambda k:(z**k-z**(-k))/(2*I)
d=lambda f:s.expand(I*z*s.diff(f,z)/2)
P=c(1)+c(3)/3
Q=sn(1)+sn(3)
A=sn(3)+sn(5)
B=c(3)+s.Rational(3,5)*c(5)
for f in [P,Q,A,B]:
    for v in (-I,I):
        assert s.simplify(f.subs(z,v))==s.simplify(d(f).subs(z,v))==0
for g,f,target in [(P,A,s.Rational(1,8)),(Q,B,-s.Rational(21,40)),(P,B,0),(Q,A,0)]:
    e=(d(d(g))+s.Rational(3,2)*g)*(-d(f)*c(2)/2+(d(d(f))+s.Rational(3,2)*f)*sn(2))-d(g)*(s.Rational(3,4)*f*c(2)-d(f)*sn(2)/2)/2
    v=s.expand(e)
    assert v.coeff(z,0)==target
    assert all(a.as_powers_dict().get(z,0)%2==0 for a in s.Add.make_args(v))
print('exact Mode I/II isochoric contour witnesses with unchanged faces: PASS')
