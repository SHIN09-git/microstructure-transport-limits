from fractions import Fraction as F
e=(1,1,1,1); r=(1,1,-1,-1)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mul(x,c): return tuple(c*t for t in x)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def had(a,b): return tuple(x*y for x,y in zip(a,b))

for sigma,k,s in [
    ((1,1,F(11,10),1),(1,2,1,1),(1,0,0,0)),
    ((1,F(6,5),1,F(7,5)),(1,1,F(4,3),1),(1,F(1,2),0,0)),
    ((F(11,10),1,F(21,20),1),(F(11,10),1,F(21,20),1),(F(1,3),0,1,0)),
]:
    def wd(a,b): return dot(had(sigma,a),b)
    a,b,c=wd(e,e),wd(e,r),wd(r,r); det=a*c-b*b
    def Q(x):
        d,f=wd(x,e),wd(x,r)
        return add(add(x,mul(e,-(c*d-b*f)/det)),mul(r,-(a*f-b*d)/det))
    v=add(mul(e,F(4)*c/det),mul(r,-F(4)*b/det))
    assert wd(v,e)==4 and wd(v,r)==0
    q0=Q(had(s,e)); q1=Q(had(s,r))
    H0=dot(r,had(k,r)); G0=dot(r,had(k,e))
    g0=add(e,mul(r,-G0/H0))
    for tau in (F(1,10),F(1,17),F(2,13)):
        H=H0+tau**2*wd(q1,q1); G=G0+tau**2*wd(q1,q0)
        g=add(e,mul(r,-G/H))
        sg=had(s,g)
        Electric=mul(add(sg,mul(Q(sg),-1)),-tau)
        J=had(sigma,add(Electric,mul(sg,tau)))
        assert dot(J,e)==dot(J,r)==0
        assert -dot(Electric,e)==tau*wd(v,sg)
        z=add(g,mul(g0,-1))
        assert dot(z,z)<=tau**4*max(sigma)**2*dot(had(s,g0),had(s,g0))
    print('weighted current pairing and thermal force bound pass at three coupling levels')
