from decimal import Decimal as D, getcontext
getcontext().prec=120
a=D('.4'); b=D(1); L=D(1); inner=D(9); outer=D(4)
def rcalc(y,b,m,p):
    k=(p/(L*m)).sqrt()
    Q=(y+m/b)/(m*k)
    return (1-Q)/(1+Q)
for p in map(D,(25,100,400,1600,6400)):
    ki=(p/inner).sqrt(); ko=(p/outer).sqrt()
    t=(-2*ki*a).exp()
    Ya=inner*(ki*(1+t)/(1-t)-1/a)
    Ra=rcalc(Ya,a,outer,p)
    Rb=Ra*(-2*ko*(b-a)).exp()
    Yb=outer*(ko*(1-Rb)/(1+Rb)-1/b)
    recovered_Rb=rcalc(Yb,b,outer,p)
    recovered_Ra=recovered_Rb*(2*ko*(b-a)).exp()
    recovered_Ya=outer*(ko*(1-recovered_Ra)/(1+recovered_Ra)-1/a)
    assert abs(recovered_Ya-Ya)<D('1e-60')
    interior_origin=rcalc(recovered_Ya,a,inner,p)*(2*ki*a).exp()
    assert abs(interior_origin+1)<D('1e-60')
depth=-abs(recovered_Rb).ln()/(2*ko)
assert abs(depth-(b-a))<D('.03')
print('two-layer decimal replay: exact-form stripping reproduces interior admittance at five frequencies')
print('nominal thickness 0.6; one finite high-frequency log estimate', format(depth,'.6f'))
