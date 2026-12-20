from fractions import Fraction as F

e=(1,1,1,1); r=(1,1,-1,-1)
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def mul(x,c): return tuple(c*t for t in x)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def had(a,b): return tuple(x*y for x,y in zip(a,b))

for h,sigma,b,s in [
    (F(0),(1,100,1,100),(0,0,0,0),(1,0,F(1,2),F(1,3))),
    (F(1,10),(1,100,1,4),(F(1,10),F(-1,10),0,F(1,20)),(1,F(1,4),0,F(3,5))),
    (F(1,5),(1,1,50,100),(F(-1,5),0,F(1,5),F(1,10)),(F(1,4),0,1,F(3,4))),
]:
    k=tuple(x*(1+y) for x,y in zip(sigma,b))
    def wd(a,b): return dot(had(sigma,a),b)
    a,c,d=wd(e,e),wd(e,r),wd(r,r)
    det=a*d-c*c
    def Q(x):
        z,w=wd(x,e),wd(x,r)
        return add(add(x,mul(e,-(d*z-c*w)/det)),mul(r,-(a*w-c*z)/det))
    base=add(e,mul(r,-c/d))
    l=wd(base,base)
    for tau in (F(1,10),F(1,3),F(1,2)):
        q0=Q(had(s,e)); q1=Q(had(s,r))
        g=add(e,mul(r,-(dot(r,had(k,e))+tau**2*wd(q1,q0))/(dot(r,had(k,r))+tau**2*wd(q1,q1))))
        v=wd(had(s,base),g)/l
        m=wd(had(s,base),base)/l
        gamma=1-tau**2/(1-h)
        eps=h*h/(4*gamma*(1-h)**2)
        assert gamma>0
        if v<gamma*m:
            assert (gamma*m-v)**2 <= h*h*m/(1-h)**2
        assert -eps<=v<=1+eps
    print('metric range and field-weighted inequality hold at three amplitudes')
