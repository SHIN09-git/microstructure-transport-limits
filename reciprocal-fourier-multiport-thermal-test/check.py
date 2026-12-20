from fractions import Fraction as F
def mul(a,b): return (a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0])
def div(a,b):
    den=b[0]**2+b[1]**2
    r,i=mul(a,(b[0],-b[1]))
    return F(r,den),F(i,den)
x=(2,4)
z=mul(mul(x,x),x)
z=(z[0]-2*x[0],z[1]-2*x[1])
n=mul(x,x)
imc=div((1,0),z)[1]
ima=div((n[0]-1,n[1]),z)[1]
assert imc==F(3,1130) and ima==-F(223,1130) and ima*ima-imc*imc>0
print("ordinary Fourier chain: cross Im=3/1130, auto Im=-223/1130")
print("two-port dissipation determinant positive")
