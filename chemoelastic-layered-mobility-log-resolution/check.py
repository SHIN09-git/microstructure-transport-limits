import math
def state(k,r):
    e=math.sin(k/2); h=math.cos(k/2)
    if r<=.5: return math.sin(k*r),0
    v=h+6*e/k
    A=k*(r-.5)/2
    z=math.cos(A)*e+math.sin(A)*v/2
    flux=-2*math.sin(A)*e+math.cos(A)*v-4*z/(k*r)
    return z,flux
def f(k): return state(k,1)[1]
def roots():
    roots=[]
    a=.2; y=f(a)
    for i in range(1,3001):
        b=.2+i*.03; z=f(b)
        if z*y<0:
            lo,hi=a,b; sl=y
            for _ in range(45):
                m=(lo+hi)/2
                if f(m)*sl<=0: hi=m
                else: lo=m
            roots.append((lo+hi)/2)
        a,y=b,z
    return roots
r=roots()
assert len(r)>=15
for k in r[:15]:
    z=state(k,1)[0]
    num=-(z*(f(k+1e-5)-f(k-1e-5))/(2e-5))/2
    integral=sum(state(k,(j+.5)/20000)[0]**2/20000 for j in range(20000))
    assert abs(num-integral)<1e-6 and abs(z)>.1
assert all(y-x>1 for x,y in zip(r,r[1:]))
print('layered radial determinant: at least 15 roots, nonzero boundary traces, spaced roots')
print('two-layer Wronskian slopes match independent midpoint integrals at first 15 roots')
