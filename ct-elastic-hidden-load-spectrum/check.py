from fractions import Fraction as F
from random import Random
rng=Random(20883)
def forms(la,lb,ma,mb,f,e):
    pa=la+2*ma;pb=lb+2*mb;T=e[0]+e[1]
    j=(e[2]+T*(f*la/pa+(1-f)*lb/pb))/(f/pa+(1-f)/pb)
    ra=(j-la*T)/pa; rb=(j-lb*T)/pb
    force=2*(ma-mb)*e[0]+la*(T+ra)-lb*(T+rb)
    return rb-ra,force
for _ in range(160):
    ma=F(rng.randint(1,12),7);mb=F(rng.randint(1,12),11)
    la=F(rng.randint(-2,9),7)+ma;lb=F(rng.randint(-2,9),7)+mb
    v=F(rng.randint(1,11),12)
    ua=2*ma*(la+2*ma)/(la+3*ma); ub=2*mb*(lb+2*mb)/(lb+3*mb)
    va=2*ma*ma/(la+3*ma); vb=2*mb*mb/(lb+3*mb)
    den=(ua+ub)**2-(va-vb)**2
    Q=(ub*(ua*ua-va*va)+ua*(ub*ub-vb*vb))/den
    R=(ua*vb+ub*va)/den; W=(ua+ub)/den
    assert Q>0 and R>0 and W>0 and -Q*W-R*R<0
    if ma!=mb:
        e=tuple(map(F,(1,-1,0)))
        assert forms(la,lb,ma,mb,v,e)==(0,2*(ma-mb))
        e1=tuple(map(F,(1,0,0)));e2=tuple(map(F,(0,0,1)))
        assert forms(la,lb,ma,mb,v,e1)[0] or forms(la,lb,ma,mb,v,e2)[0]
        u,w=la-lb,2*(ma-mb)
        anchor=(u,-2*u-w,u)
        assert forms(la,lb,ma,mb,v,anchor)==(0,0)
print('exact half-space coefficient signs, rank and null-load cases',160)
for _ in range(40):
    ma=mb=F(rng.randint(1,9),7)
    la=F(rng.randint(1,8),7);lb=F(rng.randint(1,8),5)
    u=2*ma*(la+2*ma)/(la+3*ma); U=2*ma*(lb+2*ma)/(lb+3*ma)
    v=2*ma*ma/(la+3*ma); V=2*ma*ma/(lb+3*ma)
    h=(u+U)**2-(v-V)**2
    Q=(U*(u*u-v*v)+u*(U*U-V*V))/h
    R=(u*V+U*v)/h; W=(u+U)/h
    assert Q+4*ma*R-4*ma*ma*W==0
print('exact Hill cancellation in the rough-interface symbol',40)
print('PASS')
