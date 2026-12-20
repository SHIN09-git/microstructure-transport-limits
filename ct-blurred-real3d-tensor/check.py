import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import LinearOperator,cg
from itertools import product
aa=1.;bb=.4;kappa=.01
H=2*aa*bb/(aa+bb)

def check3(j,eps,nx=28):
    hx=1/(j*nx)
    top=[0.]
    while top[-1]<.5-1e-14:
        top.append(min(.5,top[-1]+hx*1.09**(len(top)-1)))
    Z=np.array(sorted(set(np.r_[.5-np.array(top[:0:-1]),.5+np.array(top),.5-1/(2*j),.5+1/(2*j)])))
    hz=np.diff(Z);nz=len(hz)
    shape=(nx,nx,nz);n=np.prod(shape)
    X=np.arange(nx)[:,None,None]*hx;Y=np.arange(nx)[None,:,None]*hx
    D=np.where(Z[:-1]<.5,aa,bb)
    S=np.arange(n).reshape(shape)
    offs=list(product((0,1),repeat=3))
    IX=np.array([np.roll(S,tuple(-i for i in o),(0,1,2)).ravel() for o in offs])
    mm=np.zeros((8,8,n)); rhs=np.zeros((2,8,n)); direct=0.
    gg=(1-1/np.sqrt(3))/2
    for qx,qy,qz in product((gg,1-gg),repeat=3):
        x=X+qx*hx;y=Y+qy*hx;zz=Z[:-1]+qz*hz
        cx=2*np.pi*j*x;cy=2*np.pi*j*y
        h=eps*(np.cos(cx)+np.cos(cy))
        px=-eps*2*np.pi*j*np.sin(cx);py=-eps*2*np.pi*j*np.sin(cy)
        r=2*j*(zz-.5)
        chi=np.where(abs(r)<1,(1-r*r)**2,0)
        chi1=np.where(abs(r)<1,-8*j*r*(1-r*r),0)
        w=h*chi1; d=1+w; assert np.min(d)>.9
        u=px*chi; v=py*chi; s2=u*u+v*v
        zcoef=(1+s2)/d
        g=np.array([[(1 if o[0] else -1)*(qy if o[1] else 1-qy)*(qz if o[2] else 1-qz)/hx,
                     (1 if o[1] else -1)*(qx if o[0] else 1-qx)*(qz if o[2] else 1-qz)/hx,
                     (1 if o[2] else -1)*(qx if o[0] else 1-qx)*(qy if o[1] else 1-qy)/hz] for o in offs],dtype=object) if False else None
        ggx=np.array([(1 if o[0] else -1)*(qy if o[1] else 1-qy)*(qz if o[2] else 1-qz)/hx for o in offs])
        ggy=np.array([(1 if o[1] else -1)*(qx if o[0] else 1-qx)*(qz if o[2] else 1-qz)/hx for o in offs])
        ggz=np.array([(1 if o[2] else -1)*(qx if o[0] else 1-qx)*(qy if o[1] else 1-qy)/hz for o in offs])
        v0=hx*hx*hz/8
        direct+=np.sum(v0*H*H/D*(s2+w*w)/d)
        for i in range(8):
            dx,dy,dz=ggx[i],ggy[i],ggz[i]
            rhs[0,i]+=(D*v0*(dx*w-dz*u)).ravel()
            rhs[1,i]+=(H*v0*(-dx*u-dy*v+dz*(s2-w)/d)).ravel()
            for l in range(8):
                xx,yy,zz=ggx[l],ggy[l],ggz[l]
                mk=(d*(dx*xx+dy*yy)-u*(dx*zz+dz*xx)-v*(dy*zz+dz*yy)+zcoef*dz*zz)
                mm[i,l]+=(D*v0*mk).ravel()
    R=np.broadcast_to(IX[:,None,:],mm.shape)
    Cc=np.broadcast_to(IX[None,:,:],mm.shape)
    L=coo_matrix((mm.ravel(),(R.ravel(),Cc.ravel())),shape=(n,n)).tocsr()
    B=[np.bincount(IX.ravel(),r.ravel(),minlength=n) for r in rhs]
    assert max(abs(v.sum()) for v in B)<1e-9
    Mz=np.zeros((nz,nz));Sz=np.zeros((nz,nz))
    for k in range(nz):
        l=(k+1)%nz
        Mz[k,k]+=D[k]*hz[k]/3;Mz[l,l]+=D[k]*hz[k]/3
        Mz[k,l]+=D[k]*hz[k]/6;Mz[l,k]+=D[k]*hz[k]/6
        Sz[k,k]+=D[k]/hz[k];Sz[l,l]+=D[k]/hz[k]
        Sz[k,l]-=D[k]/hz[k];Sz[l,k]-=D[k]/hz[k]
    t=2*np.pi*np.arange(nx)/nx
    Sm=2*(1-np.cos(t))/hx; Mm=hx*(2+np.cos(t))/3
    Cs=[[cho_factor((Sm[a]*Mm[b]+Mm[a]*Sm[b])*Mz+(Mm[a]*Mm[b])*Sz+(1/nz if (a==0 and b==0) else 0.),overwrite_a=True,check_finite=False)
        for b in range(nx)] for a in range(nx)]
    def pre(x):
        W=np.fft.fft2(x.reshape(shape),axes=(0,1))
        for i in range(nx):
            for j in range(nx):
                W[i,j]=cho_solve(Cs[i][j],W[i,j],check_finite=False)
        return np.fft.ifft2(W,axes=(0,1)).real.ravel()
    Zz=LinearOperator((n,n),matvec=lambda w:L@w+np.mean(w),dtype=float)
    PP=LinearOperator((n,n),matvec=pre,dtype=float)
    values=[]
    for b in B:
        v,info=cg(Zz,b,M=PP,rtol=1e-8,atol=1e-14,maxiter=400)
        assert info==0
        values.append(float(np.dot(v,b)))
    return j*j*values[0],j*j*(direct-values[1]),n

for m in (4,8,16,32):
    e=kappa/m**2
    j1=check3(m,e)
    j2=check3(2*m,e)
    t0=(aa-bb)**2*2*np.pi*m*e**2/(2*(aa+bb)*np.tanh(np.pi*m))
    n0=2*H*H/(aa*bb)*t0
    tang=(j2[0]-j1[0])/t0
    norm=(j2[1]-j1[1])/n0
    assert .98<tang<1.02 and .98<norm<1.07
    print(m,'Q1 mapped nodes',j1[2],j2[2],'tangential and normal difference ratios, rounded ppm',round(tang*10**6),round(norm*10**6),flush=True)
print('PASS')
