import numpy as np
from scipy.integrate import solve_ivp, quad
a,b=.2,.8
l=m=1.
beta=m/(l+m)
def pert(z):
    v=(z-.5)/.3
    if abs(v)>=1:return 0.,0.
    w=1-v*v
    g=w**4
    gp=-8*v*w**3/.3
    gpp=(-8*w**3+48*v*v*w**2)/.09
    return -g-(2*g+4*z*gp+z*z*gpp)/(2*beta*beta),g
def forward(k,d):
    t=k*b
    y0=np.array([[t-beta,t-1-beta],[-1-beta-t,-beta-t],[-2*m*k*t,2*m*k*(1-t)],[2*m*k*(1+t),2*m*k*t]])
    def ode(z,y):
        dl,dm=pert(z)
        L,M=l+d*dl,m+d*dm
        u,w,p,q=y.reshape(4,2)
        return np.array([p/M-k*w,(q+L*k*u)/(L+2*M),4*M*(L+M)/(L+2*M)*k*k*u-L/(L+2*M)*k*q,k*p]).ravel()
    y=solve_ivp(ode,[b,0],y0.ravel(),rtol=2e-12,atol=2e-13,method='DOP853').y[:,-1].reshape(4,2)
    c=np.linalg.solve(y[2:],np.array([0.,-1.]))
    return y[1]@c,y[0]@c
for k in [.7,1.2,2.3]:
    base,xb=forward(k,0.)
    stiff=1e-3
    c,x=forward(k,stiff); d,y=forward(k,-stiff)
    c2,x2=forward(k,stiff/2);d2,y2=forward(k,-stiff/2)
    target=2*k*quad(lambda z:z*pert(z)[1]*np.exp(-2*k*z),a,b,epsabs=1e-13)[0]/(m*m)
    q=(c+d-2*base)/(c2+d2-2*base)
    cubic=abs(c-d)/abs(c2-d2)
    cross=(x-y)/(2*stiff)
    assert c>base and d>base and 3.99<q<4.01 and 7.9<cubic<8.1
    assert abs(cross-target)<.002*target
    print(f"k={k:.1f}: symmetric quadratic ratio {q:.2f}; opposite cubic ratio {cubic:.2f}; cross derivative relative defect {abs(cross-target)/target:.4f}")
