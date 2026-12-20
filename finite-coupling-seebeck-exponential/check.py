from fractions import Fraction as F

e=(1,1,1,1)
r=(1,1,-1,-1)
def dot(v,w): return sum(x*y for x,y in zip(v,w))
def mul(v,z): return tuple(z*x for x in v)
def add(v,w): return tuple(x+y for x,y in zip(v,w))
def had(v,w): return tuple(x*y for x,y in zip(v,w))
def Q(v): return add(add(v,mul(e,-dot(e,v)/F(4))),mul(r,-dot(r,v)/F(4)))

cases=[
    ((1,2,1,1),(1,0,0,0)),
    ((1,1,2,1),(1,F(1,2),0,0)),
    ((F(11,10),1,F(21,20),1),(F(1,3),0,1,0)),
]
for k,s in cases:
    sr,se=had(s,r),had(s,e)
    rs=Q(sr); es=Q(se)
    H0=dot(r,had(k,r)); G0=dot(r,had(k,e))
    g0=add(e,mul(r,-G0/H0))
    for tau in (F(1,10),F(1,50),F(1,100)):
        H=H0+tau*tau*dot(rs,rs); G=G0+tau*tau*dot(rs,es)
        g=add(e,mul(r,-G/H))
        d=add(g,mul(g0,-1))
        assert dot(d,d)<=tau**4*dot(had(s,g0),had(s,g0))
    print('three rational coupling levels satisfy the localized exact-projection norm bound')
assert -F(35,100)+3*F(1,10)**2<=-F(3,10)
assert -F(3,20)+F(1,20)==-F(1,10)
print('strictly positive common shift retains the certified negative margin')
