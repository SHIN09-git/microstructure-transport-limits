"""Approximate conforming fields found by SciPy; all reported 3D bounds
are independently evaluated by ceiling exact rational energies."""
from fractions import Fraction as F
from pathlib import Path
import argparse
import numpy as np

ROWS=[
(".001",".001",".2",".10",".12",".0005",".01",".0005"),
(".0002",".00014",".3357",".0588",".07535",".00007",".006",".002"),
]
DEN=10**13
Q=10**20

def setup(row, nx, nh, nl):
    r,a,ell,t1,t2,rodx,rodz,eta=map(F,row)
    flat=1-a-ell-2*t1-2*t2
    c=(F(1,2)-a*r-ell*(1-r)-t1*r-t2*(1-r))/(t1+t2+flat)
    xe=[F(0),rodx/2,a/2,a/2+t1,F(1,2)-ell/2-t2,F(1,2)-ell/2,F(1,2)-rodx/2,F(1,2)]
    fe=[r,r,r,c,c,1-r,1-r,1-r]
    xe+= [1-u for u in xe[-2::-1]]
    fe+= fe[-2::-1]
    assert xe==sorted(set(xe)) and fe[0]==fe[-1]
    steps=[]
    for i in range(len(xe)-1):
        # Both ends graded with rational squared steps, plus exactly the
        # boundaries of the thin projection patches and phase junctions.
        us=sorted(set([F(k,nx)**2/2 for k in range(nx)]+[1-F(k,nx)**2/2 for k in range(1,nx+1)]))
        for u in us:
            steps.append((xe[i]+u*(xe[i+1]-xe[i]),fe[i]+u*(fe[i+1]-fe[i])))
    steps.append((xe[-1],fe[-1]))
    N=len(steps)-1; M=nh+2*nl
    pts=[]
    for x,f in steps:
        yy=[-f/2-(1-f)*F(nl-j,nl)**3/2 for j in range(nl)]
        yy+= [-f/2+f*F(j,nh) for j in range(nh)]
        yy+= [f/2+(1-f)*F(j,nl)**3/2 for j in range(nl+1)]
        pts.extend([(x,y) for y in yy])
    pts=np.array(pts,dtype=object)
    elems=[];indices=[]; lab=[]; plus_A=[];plus_B=[]
    for i in range(N):
        xc=(steps[i][0]+steps[i+1][0])/2
        ia=abs(xc-F(1,2))<rodx/2
        ib=min(xc,1-xc)<rodx/2
        for j in range(M):
            one=nl<=j<nl+nh
            for ij in (((i,j),(i+1,j),(i+1,j+1)),((i,j),(i+1,j+1),(i,j+1))):
                elems.append([(M+1)*ii+jj for ii,jj in ij])
                indices.append([(ii%N)*M+(jj%M) for ii,jj in ij])
                lab.append(one);plus_A.append(ia);plus_B.append(ib)
    conn=np.asarray(elems); ids=np.asarray(indices)
    X=np.asarray(pts,dtype=float)[conn]
    g=np.stack([X[:,[1,2,0],1]-X[:,[2,0,1],1],X[:,[2,0,1],0]-X[:,[1,2,0],0]],axis=-1)
    det=(X[:,1,0]-X[:,0,0])*(X[:,2,1]-X[:,0,1])-(X[:,1,1]-X[:,0,1])*(X[:,2,0]-X[:,0,0])
    assert np.all(det>0)
    g/=det[:,None,None]
    return pts,conn,ids,g,det/2,np.asarray(lab),np.asarray(plus_A),np.asarray(plus_B),eta,rodz

def find(ids,g,area,sigma,edim):
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import spsolve
    z=sigma*area
    loc=np.einsum("eid,ejd,e->eij",g,g,z)
    n=ids.max()+1
    mat=coo_matrix((loc.ravel(),(np.repeat(ids,3,axis=1).ravel(),np.tile(ids,(1,3)).ravel())),shape=(n,n)).tocsr()
    rhs=np.zeros(n)
    np.add.at(rhs,ids.ravel(),(-z[:,None]*g[:,:,edim]).ravel())
    value=np.concatenate([[0],spsolve(mat[1:,1:],rhs[1:])])
    return np.rint(value*DEN).astype(np.int64)

def evaluate(data,values):
    pts,conn,ids,g,area,labs,hi,lo,eta,qz=data
    sums=[0]*8
    area_sum=F(0); high_sum=F(0)
    for k, es in enumerate(conn):
        ps=pts[es]
        xs,ys=ps[:,0],ps[:,1]
        det=(xs[1]-xs[0])*(ys[2]-ys[0])-(ys[1]-ys[0])*(xs[2]-xs[0])
        assert det>0
        area_sum+=det/2
        if labs[k]:
            high_sum+=det/2
        gx=(ys[1]-ys[2],ys[2]-ys[0],ys[0]-ys[1])
        gy=(xs[2]-xs[1],xs[0]-xs[2],xs[1]-xs[0])
        a0=F(1) if labs[k] else eta
        aH=F(1) if hi[k] else a0
        aL=eta if lo[k] else a0
        pair=[[a0,aH,aL],[1+eta-a0,1+eta-aH,1+eta-aL]]
        js=ids[k]
        for i,z in enumerate(values):
            v0=int(z[js[0]]); dv1=int(z[js[1]])-v0;dv2=int(z[js[2]])-v0
            dx=(gx[1]*dv1+gx[2]*dv2)/(DEN*det)
            dy=(gy[1]*dv1+gy[2]*dv2)/(DEN*det)
            ph=i//4
            typ=i%4
            if typ:
                val=((1+dy)**2+dx**2)*det/(2*pair[ph][typ-1])
            else:
                s0,sH,sL=pair[ph]
                abar=(1-2*qz)*s0+qz*(sH+sL)
                val=((1+dx)**2+dy**2)*abar*det/2
            scaled=val*Q
            sums[i]+=-(-scaled.numerator//scaled.denominator)
    assert area_sum==1 and high_sum==F(1,2)
    bounds=[F(v,Q) for v in sums]
    upperA,d0,dH,dL,upperB,e0,eH,eL=bounds
    lowerA=(1-2*qz)/d0+qz/dH+qz/dL
    lowerB=(1-2*qz)/e0+qz/eH+qz/eL
    assert lowerA<=upperA and lowerB<=upperB
    return lowerA,upperA,lowerB,upperB,lowerA/upperB,upperA/lowerB

def solve(row,nx,nh,nl,save=None):
    data=setup(row,nx,nh,nl)
    pts,conn,ids,g,area,labs,hi,lo,eta,qz=data
    if save is None or not save.is_file():
        f=float(eta); q=float(qz)
        s0=np.where(labs,1.,f)
        sH=np.where(hi,1.,s0)
        sL=np.where(lo,f,s0)
        values=[]
        for a0,aH,aL in ([s0,sH,sL],[1+f-s0,1+f-sH,1+f-sL]):
            abar=(1-2*q)*a0+q*(aH+aL)
            values.extend([find(ids,g,area,abar,0),find(ids,g,area,1/a0,1),find(ids,g,area,1/aH,1),find(ids,g,area,1/aL,1)])
        if save is not None: np.savez_compressed(save, *values)
    else:
        z=np.load(save,allow_pickle=False)
        values=[z[f'arr_{i}'] for i in range(8)]
        assert all(v.ndim==1 and len(v)==ids.max()+1 and np.issubdtype(v.dtype,np.integer) for v in values)
    result=evaluate(data,values)
    return len(conn),result

if __name__=='__main__':
    pa=argparse.ArgumentParser()
    pa.add_argument('--nx',type=int,default=25)
    pa.add_argument('--nh',type=int,default=28)
    pa.add_argument('--nl',type=int,default=42)
    pa.add_argument('--cache',type=Path)
    pa.add_argument('--verify-only',action='store_true')
    pa.add_argument('--detailed',action='store_true')
    args=pa.parse_args()
    assert args.nx>0 and args.nh>0 and args.nl>0
    if args.cache is not None: args.cache.mkdir(parents=True, exist_ok=True)
    if args.verify_only: assert args.cache is not None
    advertised=[('0.11316','0.11727','0.006249','0.006305','17.94','18.77'),('0.09227','0.09678','0.005326','0.005338','17.28','18.18')]
    for i,row in enumerate(ROWS):
        save=None if args.cache is None else args.cache/('rod-layers%d-%d-%d-%d.npz'%(i,args.nx,args.nh,args.nl))
        if args.verify_only: assert save.is_file()
        nz,(AL,AU,BL,BU,Ql,Qu)=solve(row,args.nx,args.nh,args.nl,save)
        if (args.nx,args.nh,args.nl)==(25,28,42):
            a0,a1,b0,b1,q0,q1=map(F,advertised[i])
            assert a0<AL<=AU<a1 and b0<BL<=BU<b1 and q0<Ql<=Qu<q1
            printable=advertised[i]
            print(f"row {i+1}: {nz} triangles; k_A inside [{printable[0]}, {printable[1]}]; k_B inside [{printable[2]}, {printable[3]}]; ratio inside [{printable[4]}, {printable[5]}]")
        if args.detailed or (args.nx,args.nh,args.nl)!=(25,28,42):
            print("exact rational",AL,AU,BL,BU,Ql,Qu)
            print("illustrative decimal",float(AL),float(AU),float(BL),float(BU),float(Ql),float(Qu))
