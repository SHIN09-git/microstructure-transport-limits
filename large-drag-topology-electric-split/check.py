from fractions import Fraction as F
def inverse(a,b,c):
    d=a*c-b*b
    return c/d,-b/d,a/d
# Positive unpenalized energy [[2,1],[1,3]], drag on coordinate 2.
for h in (1,10,100,1000):
    u,v,w=inverse(F(2),F(1),F(3+h))
    assert u>F(1,2) and h*w<1
    assert u-F(1,2)==F(1,2*(5+2*h))
    assert v==F(-1,5+2*h)
    assert h*w==F(2*h,5+2*h)
    print('drag',h,'strong-axis',u,'scaled weak-axis',h*w)
for h in (F(1,4),F(1,2)):
    for w in (F(1,8),F(1,3)):
        sig=F(1000)
        exact=h/(w+(1-w)/sig)
        assert exact<h/w
        assert h/w-exact==h*(1-w)/(w*(w*sig+1-w))
        print('slit',h,'screen',w,'perfect-electrical axial coefficient',h/w)
