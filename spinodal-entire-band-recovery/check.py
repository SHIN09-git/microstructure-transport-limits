import sympy as s
p,z=s.symbols("p z")
I=s.eye(2); A=s.diag(2,3); B=s.Matrix([[1,2],[2,8]]); D=s.diag(3,4)
X=-p*B-p*p*A
Y=-p*(B+D)-p*p*A
def tr2(F):return F.applyfunc(lambda v:s.series(v,p,0,3).removeO().expand())
for F,G in [((I+Y+Y*Y/2)*(I+X+X*X/2),(I+X+X*X/2)*(I+Y+Y*Y/2))]:
    f=tr2(F); g=tr2(G)
    U1=f.applyfunc(lambda a:a.coeff(p,1))
    U2=(f+g).applyfunc(lambda a:a.coeff(p,2)/2)
    assert U1==-2*B-D and U1*U1/2-U2==2*A
for n in (3,5):
    xs=[1+s.Rational(i,n) for i in range(n+1)]
    f=sum((z-1)**j/s.factorial(j) for j in range(n+1))
    v=s.interpolate([(a,f.subs(z,a)) for a in xs],z)
    assert s.expand(v-f)==0
print("direct propagator moments and exact exterior polynomial reconstruction: PASS")
