from fractions import Fraction as F
for p in map(F,(1,2,5,10)):
    h=1/(p+2); S=1+h
    for s in map(F,(1,2,7)):
        G=s*h/(1+s*S); predicted=p*h*G
        # Direct linear state and force balance from H=2, M=1, fm=1, Cm=1.
        # mu=2c-F, pc+mu=I=1, u=c+F, F=-s*u
        c=1/(p+2+s/(1+s)); force=-s*c/(1+s); mu=2*c-force
        open_mu=2/(p+2)
        assert G==-force and predicted==mu-open_mu
p=1j
h=1/(p+2); S=1+h
d=p*h*h/(1+S)
assert abs(d-(9+8j)/145)<1e-15
assert abs(d-p*abs(h)**2/(1+S))>.01
print('12 exact force/control closures at positive Laplace p')
print('at p=i, spectral increment (9+8i)/145: h squared, not magnitude squared')
