from fractions import Fraction as F
a,b,f=F(1),F(20),F(1,2); k=1-f
p=(b-a)/(b+a); q=(b-a)/(2+b+a)
def h(z,x,u): return z*(1-x*x*u+x*k)/(1-x*x*u-x*k)
def G(u): return (b+1)*h((a+1)/(b+1),q,u)-b*h(a/b,p,u)-1
assert (G(0),G(F(1,4)),G(f))==(F(722,621),F(709004,533005),F(722,3965))
assert G(F(1,4))>max(G(0),G(f))
def sig2(u): return (1+a)*q**3*(1-k*p-u*p*p)**2-a*p**3*(1-k*q-u*q*q)**2
assert sig2(0)>0>sig2(f)
assert sig2(F(270,1000))>0>sig2(F(271,1000))
shell=lambda k,u,x:k*((1+u)*x+(1-u)*k)/((1-u)*x+(1+u)*k)
for z in (F(1,20),F(2,21),F(1)):
    u=F(1,4); out=k/(1-u); al=(1-z)/(1+z)
    assert shell(z,out,shell(1,u,z))==h(z,al,u)
    assert 1-out+out*u==f
print("strict two-shell improvement; exact derivative root bracket 0.270--0.271")
