from math import exp, expm1, log, sqrt

def integ(fun,lo,hi,n=100000):
    h=(hi-lo)/n
    return h*sum(fun(lo+(i+.5)*h) for i in range(n))

a,g=1.0,2.0
m0=a*g
yc=1/m0**2
ystar=yc*exp(-2)
def L(y):
    return g*(2*y**1.5/3 if y<=1 else y-1/3)
def cost(y):
    if y>=yc: return L(y)
    return L(y)+integ(lambda t: (a*g*sqrt(t)-1-log(a*g*sqrt(t)))/a,y,yc,4096)
rate=(1/6-exp(-2)/2)/(a*m0*m0)
assert abs(cost(ystar)-rate)<2e-9
for y in [0.,ystar/2,ystar*.99,ystar*1.01,ystar*2,yc,1.]:
    assert cost(y)>rate

q=0.
for _ in range(100):
    q=exp(-m0*(1-q))
assert 0.20<q<0.21
def one_short_window(h):
    def cumulative(t):
        return g*(2*t**1.5/(3*sqrt(h)) if t<h else t-h/3)
    # First arrival after h: all windows have mean m0. Earlier: only first is varying.
    return exp(-cumulative(h))*(1-q)+integ(lambda t:g*sqrt(t/h)*exp(-cumulative(t))*(-expm1(-(1-q)*(cumulative(t+a)-cumulative(t)))),0,h)
print(f"optimal scaled first point y* = {ystar:.9f}")
print(f"closed large-H rate = {rate:.9f}; fixed-grid quadrature agrees")
print(f"aligned first-trigger probability = {1-q:.9f}")
v=[one_short_window(h) for h in [0.1,0.5,1.]]
assert 1-q>v[0]>v[1]>v[2]>0.
print("one-short-window survival H=.1,.5,1:",*(f"{x:.9f}" for x in v))
