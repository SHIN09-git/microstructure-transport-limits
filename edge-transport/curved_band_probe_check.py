from fractions import Fraction as F
R0,rho,b0,L,h,H,eps=map(F,[".15",".04",".001",".06",".0005","0",".000001"])
r=min(rho,(R0-b0)/4)
k=1/(R0-b0-2*r); c=1-b0/(r*(1-k*r)); k0=1/R0; k1=0
assert 0<c<1 and 0<r<=rho and k*r<=F(1,2) and b0+2*r<R0 and L<R0
s0=1+b0*k0
Gup,Sinup=F(".344"),F(".324")
assert Gup**2>s0*s0*(1/c**2-1) and Sinup**2>1-c*c
M=k0+b0*k0*k0+((s0*s0+Gup*Gup)/rho+Sinup*(2*Gup*k0+b0*k1))/c
assert M<F("38.3")
D=min(b0,H+eps+M*h*h/2)
a=D/L; lam=D*k0; G2=min(Gup**2,4*M*D)
trace=1-a+(1+G2)/(1-a); Lam=F("1.031")
assert 0<a<1 and 0<lam<1 and 2<trace<Lam+1/Lam
lower=(1-lam)**2/Lam
upper=Lam*(1+lam)/(1-lam)
assert lower>F(".9698") and upper<F("1.0311") and upper/lower<F("1.064")
print("normal alignment lower",float(c),"Hessian upper",float(M),"height upper",float(D))
print("strict certified envelope",float(lower),float(upper),"width upper",float(upper/lower))
