import math
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
from scipy.special import roots_legendre

A=1.;B=.4;kap=.01

def fepiece(m,ny,eps):
    h=.5+eps*np.cos(2*np.pi*np.arange(ny)/ny)
    z=[0.]
    while z[-1]<.5-1e-14:
        z.append(min(.5,z[-1]+2*m**(-1)/ny*1.10**(len(z)-1)))
    v=sorted(set(z+[1-x for x in z])); nl=len(v)-1
    nz=2*nl
    y=np.arange(ny)/(m*ny);Q=[]
    for i in range(ny):
        Q.append(np.r_[np.array(v[:-1])*h[i],h[i]+np.array(v[:-1])*(1-h[i])])
    Q=np.array(Q)
    Q=np.c_[Q,np.ones(ny)]
    Q=np.vstack([Q,Q[0]])
    Qy=np.r_[y,1/m]
    S=np.arange(ny*nz).reshape(ny,nz)
    Sm=np.c_[S,S[:,0]];Sm=np.vstack([Sm,Sm[0]])
    R=[];Cs=[];Ds=[]
    for u in (((0,0),(1,0),(1,1)),((0,0),(1,1),(0,1))):
        nodes=np.array([Sm[a:a+ny,b:b+nz] for a,b in u])
        yy=np.broadcast_to(np.array([Qy[a:a+ny,None] for a,b in u]),(3,ny,nz))
        zz=np.array([Q[a:a+ny,b:b+nz] for a,b in u])
        area=.5*((yy[1]-yy[0])*(zz[2]-zz[0])-(yy[2]-yy[0])*(zz[1]-zz[0]))
        assert np.min(area)>0
        gy=(np.roll(zz,-1,axis=0)-np.roll(zz,1,axis=0))/(2*area)
        gz=(np.roll(yy,1,axis=0)-np.roll(yy,-1,axis=0))/(2*area)
        w=np.r_[np.full(nl,A),np.full(nl,B)]*area
        for i in range(3):
            for j in range(3):
                R.append(nodes[i].ravel());Cs.append(nodes[j].ravel());Ds.append((w*(gy[i]*gy[j]+gz[i]*gz[j])).ravel())
    K=coo_matrix((np.concatenate(Ds),(np.concatenate(R),np.concatenate(Cs))),shape=(ny*nz,ny*nz)).tocsr()
    rhs=np.zeros(ny*nz)
    rhs[S[:,nl]]=-(A-B)*(np.roll(h,-1)-np.roll(h,1))/2
    assert abs(np.sum(rhs))<1e-14
    u=spsolve(K[1:,1:],rhs[1:])
    assert np.max(np.abs(K[1:,1:]@u-rhs[1:]))<1e-10
    return m*np.dot(u,rhs[1:]),len(rhs)

def blur_vertical_factor(m,sz):
    # Asymptotic normalization; omit high horizontal harmonics only in the replay.
    x,w=roots_legendre(128); x=(1+x)/2;w=w/2
    eps=kap/m**2
    hg=np.cos(2*np.pi*x)
    value=0.
    for l in range(-80,81):
        if l:
            u=np.expm1(-2.j*np.pi*l*eps*hg)/(-2.j*np.pi*l*eps)
        else:u=hg
        a=np.sum(w*u*np.exp(-2.j*np.pi*x))
        value+=4*abs(a)**2*np.exp(-4*np.pi**2*sz**2*l*l)
    theta=sum(np.exp(-4*np.pi**2*sz**2*l*l) for l in range(-80,81))
    return np.sqrt(value),np.sqrt(theta)


print('fixed contrast',A,B,'amplitude coefficient',kap)
for m in (4,8,16,32,64,128):
    eps=kap/m**2
    v,n=fepiece(m,96,eps);q,n2=fepiece(2*m,96,eps)
    omega=2*np.pi*m
    ref=(A-B)**2*omega*eps**2/(2*(A+B)*np.tanh(omega/2))
    c,d=blur_vertical_factor(m,.2)
    assert .97<v/ref<1.01
    assert .94<(q-v)/ref<1.02
    assert .999<c/d<1.001
    print(m,'P1 nodes lower/higher',n,n2,'rough deficit ratio rounded ppm',int(np.rint(1e6*v/ref)),'same-orientation difference ratio rounded ppm',int(np.rint(1e6*(q-v)/ref)),'Gaussian first vertical factor ratio rounded ppm',int(np.rint(1e6*c/d)))
print('PASS')
