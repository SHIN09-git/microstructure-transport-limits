from fractions import Fraction as F
A=[F(2),F(3),F(5)]; B=[0,2,5]; gamma=1; rho0=F(1)
p=[2,0,1]; q=[1,2,0]; n=3; gain=F(3,2)
assert not(set(B)&{b-gamma for b in B})
for T in [F(2),F(3),F(5)]:
    rho=rho0*T**(-gamma)
    a=[u*T**b for u,b in zip(A,B)]
    J=1/sum(1/x for x in a)
    def obs(prev):
        nex=[prev.index(i) for i in range(n)]
        affinity=F(1)
        for i in range(n):affinity*=a[i]/(rho*a[nex[i]])
        assert affinity==rho**(-n)
        return n*gain*J*(1-rho),sum(a[i]*(B[prev[i]]-B[i]+rho*(B[nex[i]]-B[i])) for i in range(n))
    i,x=obs(p); j,y=obs(q)
    assert i==j and x!=y
    assert (1-rho)/i==sum(1/(gain*w) for w in a)/n
    print(T,i,x,y)
v=[(B[p[i]]-B[i])/gain for i in range(n)]
C=-2*sum(b*w for b,w in zip(B,v))/sum(w*w for w in v)
assert C==gain
which=[B.index(B[i]+C*v[i]) for i in range(n)]
assert which==p
shifted=[(B[p.index(i)]-B[i])*rho0/gain for i in range(n)]
assert [B.index(B[i]+C*shifted[i]/rho0) for i in range(n)]==[which.index(i) for i in range(n)]
print("forward predecessor and shifted successor agree")
