from fractions import Fraction as F
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def neg(a): return (-a[0],-a[1])
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    den=b[0]*b[0]+b[1]*b[1]
    return (F(a[0]*b[0]+a[1]*b[1],den), F(a[1]*b[0]-a[0]*b[1],den))
def poly_interp(xs,ys):
    rs=[(0,0)]*len(xs)
    for i,x in enumerate(xs):
        p=[F(1)]
        for j,v in enumerate(xs):
            if j==i:continue
            z=[F(0)]*(len(p)+1)
            for w,c in enumerate(p):
                z[w]-=c*v/(x-v); z[w+1]+=c/(x-v)
            p=z
        for j,v in enumerate(p):
            rs[j]=add(rs[j],mul((v,0),ys[i]))
    return rs
def val(cs,x):
    z=(0,0)
    for c in reversed(cs): z=add(mul(z,x),c)
    return z
for k,B,ns in ((0,(3,0),(1,2,3)),(3,(2,-1),(-1,-2,-3))):
    xs=[]; ys=[]
    for n in ns:
        m=k-n; P=mul(mul((1,n),(1,m)),mul((1,2*n),(1,2*m)))
        H=div(B,P); ys.append(div((1,0),H)); xs.append(n*m)
    restored=poly_interp(xs,ys)
    for c in (1,2):
        root=(F(1,c*c),F(k,c))
        assert val(restored,root)==(0,0)
    assert restored[-1]==div((4,0),B)
    print(f'k={k}: reconstructed exact reciprocal polynomial, root real parts 1 and 1/4')
