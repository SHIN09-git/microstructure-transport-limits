from fractions import Fraction as F
a=F(1008679151,174421505738)
b=F(29159480330933588459687023,276495182300651833655296000000)
err=F(1,10**10)
c,L=10**6,256
r=F(55,2); d=F(41,2); D=F(201,2)
alpha=(D-d)/(F(49,2)-F(17,2))
assert alpha==5 and (L*L/4)**2*3<2**30 and L*L*(1+alpha**2)<2**22
C0=F(1+c,2)
H=F(L,4)*(1+F(5,6)*(2-1/r)+F(L-2*r)/(4*r*r))
p=1+F(5*(c-1),L*L)
assert min(H,C0)>1 and min(C0,F(5*(c-1))/(2*D*L))>p
assert a==(H+C0-2)/(H*C0-1)
h=F(1,10**23)
u=6*h*c*2**32; v=6*h*2**24
assert a*a*u<err and v<err
ratio=(1/(1/a+u))/(b+v)
conservative=(a-err)/(b+err)
assert ratio>conservative>F(5483,100)>F(74,10)**2
print("original endpoints:",a,b)
print("explicit inset parameter:",h)
print("exact A inverse-energy surcharge and B energy surcharge:",u,v)
print("certified A endpoint loss at most",format(float(a*a*u),'.12g'))
print("new certified exact quotient:",ratio)
print("new certified decimal quotient:",format(float(ratio),'.12f'))
print("conservative exact strict margin over 54.83:",conservative-F(5483,100))
for k,q in ((6,F(9,1048576)),(8,F(3,262144))):
    assert F(24*k,256**3)==q
    # Identity word propagation on active fraction; elsewhere common constants cancel.
    alpha=F(999,1000)
    before=(F(3,5),F(2,5)); after=(F(1,5),F(4,5))
    fixed=(F(2,7),F(5,7))
    rew=lambda p: tuple(alpha*a+(1-alpha)*b for a,b in zip(p,fixed))
    tv=lambda p,q:sum(abs(a-b) for a,b in zip(p,q))/2
    assert tv(rew(before),rew(after))==alpha*tv(before,after)
    print(f"k={k}: rewritten exact distance = alpha times {q}")
