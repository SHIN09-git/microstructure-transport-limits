from fractions import Fraction as Q
for rho in (Q(1,4),Q(1,2),Q(9,10)):
    def norm2(x,y):
        return x*x+2*rho*x*y+y*y
    xx=-rho/(1-rho*rho); yy=1/(1-rho*rho)
    assert xx+rho*yy==0 and rho*xx+yy==1
    Dfree=yy-norm2(xx,yy)/2
    Dclosed=1-norm2(0,1)/2
    assert Dfree==1/(2*(1-rho*rho))>Dclosed==Q(1,2)
    assert (norm2(xx,yy)-norm2(xx,yy-1))/2==Dclosed
    for g in (Q(0),-xx/2,-xx):
        u=-g
        v=1+rho*g
        value=v-norm2(u,v)/2
        assert Dclosed<=value<=Dfree
print('closed gap relaxation and exact elastic projection bracket: PASS')
