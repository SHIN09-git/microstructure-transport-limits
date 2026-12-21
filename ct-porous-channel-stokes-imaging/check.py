import os
os.environ['OPENBLAS_NUM_THREADS']='1'
import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import spsolve
H=.5;mu=.7;kap=.01
def harmonic(j,eps,ny=128):
    h=H+eps*np.cos(2*np.pi*np.arange(ny)/ny)
    Y=np.arange(ny+1)/(j*ny)
    z=[0.]
    while z[-1]<.5-1e-14:
        z.append(min(.5,z[-1]+2/j/ny*1.10**(len(z)-1)))
    b=sorted(set(z+[1-r for r in z])); nz=len(b)-1
    Z=np.array([np.array(b)*hh for hh in (*h,h[0])])
    S=np.arange(ny*(nz+1)).reshape(ny,nz+1); Sm=np.vstack([S,S[0]])
    rows=[];cols=[]; vals=[]
    for offs in (((0,0),(1,0),(1,1)),((0,0),(1,1),(0,1))):
        nodes=np.array([Sm[a:a+ny,b:b+nz] for a,b in offs])
        yy=np.broadcast_to(np.array([Y[a:a+ny,None] for a,b in offs]),(3,ny,nz))
        zz=np.array([Z[a:a+ny,b:b+nz] for a,b in offs])
        ar=.5*((yy[1]-yy[0])*(zz[2]-zz[0])-(yy[2]-yy[0])*(zz[1]-zz[0]))
        assert np.min(ar)>0
        gy=(np.roll(zz,-1,axis=0)-np.roll(zz,1,axis=0))/(2*ar)
        gz=(np.roll(yy,1,axis=0)-np.roll(yy,-1,axis=0))/(2*ar)
        for m in range(3):
            for n in range(3):
                rows.append(nodes[m].ravel());cols.append(nodes[n].ravel())
                vals.append(((gy[m]*gy[n]+gz[m]*gz[n])*ar).ravel())
    M=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(S.size,S.size)).tocsr()
    e=np.zeros(S.size);e[S[:,-1]]=h*(h-H)/(2*mu)
    iz=S[:,1:-1].ravel()
    e[iz]=spsolve(M[iz,:][:,iz],-(M@e)[iz])
    assert np.linalg.norm((M@e)[iz],ord=np.inf)<1e-10
    return j*mu*np.dot(e,M@e), S.size
for m in (4,8,16,32,64):
    eps=kap/m**2
    a,na=harmonic(m,eps);b,nb=harmonic(2*m,eps)
    g=H*H/(8*mu)*(2*np.pi*m)*eps*eps
    assert .97<(b-a)/g<1.02
    print(m,'P1 nodes',na,nb,'transverse mobility difference / leading value ppm',round(1e6*(b-a)/g))
print('PASS')
