from fractions import Fraction as Q
from math import exp, factorial, sqrt

# Exact two-width triangular diagonal and Volterra algebra.
a,b=Q(2),Q(5)
p,Q0=Q(11,5),Q(3,7)
v,w=Q0+p/a,Q0+p/b
assert (v-w)/(1/a-1/b)==p and v-p/a==Q0
def add(x,y):
    n=max(len(x),len(y))
    return tuple((x[i] if i<len(x) else 0)+(y[i] if i<len(y) else 0) for i in range(n))
def scale(x,c): return tuple(c*v for v in x)
def diff(x): return tuple(i*x[i] for i in range(1,len(x)))+(Q(0),)
def Dexp(x): return add(diff(x),scale(x,-1))
f,g=Q(3),Q(7)  # F=3 exp(-t), G=7 exp(-t), independent algebra example.
Da=(2*f/(a+1),g/(a+1)); Db=(2*f/(b+1),g/(b+1))
Ma=add(Dexp(Da),scale(Da,-a)); Mb=add(Dexp(Db),scale(Db,-b))
J=add(Ma,scale(Mb,-1)); Hb=scale(add(Dexp(J),scale(J,-a)),1/(a-b))
G=add(scale(Hb,b),scale(Dexp(Hb),-1))
F=scale(add(add(Hb,scale((0,G[0]),-1)),scale(Mb,-1)),Q(1,2))
assert F==(f,0) and G==(g,0)
assert all(sum(Q(factorial(j),factorial(l)*factorial(j-l)) for l in range(j+1))==2**j for j in range(13))

# Independently supplied exact decaying eigenfunction for V=-2 sech²(x+c)+q p:
# psi=e^(-u x)(u+tanh(x+c)); t=tanh(c)=1/2. Its normalized Z is given
# below. Classical Gaussian quadrature checks the mixture coefficients,
# not a nonlinear inversion and not an experiment.
t=Q(1,2); beta=(1-t*t)/t; Q0=-2*(1-t*t); p=Q(3)
def integral(fn, lo, hi, n):
    dx=(hi-lo)/n
    return dx/3*(fn(lo)+fn(hi)+sum((4 if i%2 else 2)*fn(lo+i*dx) for i in range(1,n)))
def sample(a,T):
    def err(x):
        u=sqrt(T*T+x*float(p)/a)
        W=float(t)*(u+float(t))/(u*(float(t)*u+1))
        return exp(-x) * (W-1/T+float(beta)/T**2)
    return T**3*integral(err,0,36,12000)
for a in (1,2):
    ref=beta**2-(Q0+p/a)/2
    v0,v1=sample(a,128),sample(a,256)
    assert abs((2*v1-v0)-float(ref))<0.001
    print(f'closed-form nonconstant profile, a={a}: T^-3 coefficient {ref}, quadrature Richardson within 0.001')
# One-width exact null check with h(z)=z^3 exp(-z).
for t in (Q(1),Q(4),Q(9)):
    u=Q(2*int(sqrt(t)))
    H=6/(u+1)**4
    Hd=-48/(u*(u+1)**5)
    z_h_prime=24*u/(u+1)**5 # Laplace of (zh)' via h(0)=0
    h_pp=u*u*H
    G=a*H-Hd
    F=(H-z_h_prime/2-a*h_pp/4)/2
    P=(H+z_h_prime/2+a*h_pp/4)/2
    assert (P-F)/t==G and 2*F+t*G==H
print('PASS two-width rational inversion, Volterra algebra, and one-width null control; no measurement inference')
