from fractions import Fraction as F

def endpoints(mu,eta,tau):
    s=1-eta; b=1-mu
    return (eta/(eta+s*b),
            eta+mu*eta*s/(eta+s*tau/mu),
            (eta+s*tau/b)/(eta+s*tau/b+s*b),
            eta+s*mu)
mu=F(1,2);eta=F(1,10**6);tau=F(5,10**8)
H,V,U,A=endpoints(mu,eta,tau)
assert 1<U/H<F("1.1") and 1<A/V<F("1.1")
assert endpoints(mu,eta,0)==(H,A,H,A)
assert endpoints(mu,eta,mu*(1-mu))==(H,H,A,A)
assert A/H>250000
print("axial width",float(U/H),"transverse width",float(A/V),"volume-only factor",float(A/H))
for mu in [F(1,20),F(2,5),F(1,2),F(3,4)]:
    for frac in [F(1,10),F(3,5),F(9,10)]:
        tau=frac*mu*(1-mu); s=1-eta;b=1-mu
        H,V,U,A=endpoints(mu,eta,tau)
        x=tau/b;y=1-tau/mu
        W=b/(1-x); Z=mu/y
        assert W*x+(1-W)==mu and W*x*(1-x)==tau
        assert Z*y==mu and Z*y*(1-y)==tau
        g=lambda p:1/(eta+s*p)
        h=lambda p:eta/(1-s*p)
        dg=lambda p:-s/(eta+s*p)**2
        dh=lambda p:eta*s/(1-s*p)**2
        cg=(g(1)-g(x)-dg(x)*(1-x))/(1-x)**2
        ch=(h(0)-h(y)+dh(y)*y)/y**2
        for j in range(21):
            t=F(j,20)
            assert g(t)>=g(x)+dg(x)*(t-x)+cg*(t-x)**2
            assert h(t)>=h(y)+dh(y)*(t-y)+ch*(t-y)**2
        assert W*g(x)+(1-W)*g(1)==1/U and Z*h(y)+(1-Z)*h(0)==V

z=F(19,21); m=180
lo=2*sum(z**(2*j+1)/F(2*j+1) for j in range(m))
hi=lo+2*z**(2*m+1)/((2*m+1)*(1-z*z))
p=F(1,10**7); pl=sum(p**j/F(j) for j in range(1,7)); pu=pl+p**7/(7*(1-p))
n=29_957_322
assert (n-1)*pu<lo<hi<n*pl
print("95% zero-disagreement sample count exactly",n)
