from fractions import Fraction as F
for b in (F(0), F(1,2), F(1), F(2)):
    for w in (F(1,4), F(2)):
        u=(1+b*w*w)/(1+w*w)
        v=(b-1)*w/(1+w*w)
        assert u>0
        if v<0:
            a=(1+w*w)/(2*(1-b))
            assert u*(w+2*a*v)==0
            assert u*(w+2*(a/2)*v)>0>u*(w+2*(a*2)*v)
            real=a*(u*u-v*v)-w*v
            assert real==a*(u*u+v*v)>0
        else:
            assert all(u*(w+2*a*v)>0 for a in (0,1,100))
print("eight exact dual-lag frequency examples: zero crossing or no crossing verified")
