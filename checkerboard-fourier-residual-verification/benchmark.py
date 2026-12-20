import numpy as np
from scipy.fft import fft, ifft, next_fast_len
from scipy.sparse.linalg import cg,LinearOperator
from math import pi,log

def kernel(n):
    j=np.arange(-n,n+1);s=np.zeros(2*n+1,dtype=complex)
    ix=j%2!=0;s[ix]=-2j/(pi*j[ix]);return s

def chi_builder(N,M):
    K=N+M; P=next_fast_len((2*N+1)+(2*K+1)-1)
    F=fft(kernel(K),P)
    def apply(a):
        z=ifft(fft(a,P,axis=0)*F[:,None],axis=0)[2*N:2*N+2*M+1,:]
        z=ifft(fft(z,P,axis=1)*F[None,:],axis=1)[:,2*N:2*N+2*M+1]
        out=-0.5*z
        out[M-N:M+N+1,M-N:M+N+1]+=0.5*a
        return out
    return apply

def run(N,alpha):
    H=2*N+1
    x=2*pi*np.arange(-N,N+1)[:,None]
    y=x.T; k2=x*x+y*y; k4=k2*k2
    chi=chi_builder(N,N)
    def L(a):
        v=a.reshape(H,H)
        r=k4*v-1j*alpha*(x*chi(1j*x*v)+y*chi(1j*y*v))
        r[N,N]=v[N,N]
        return r.ravel()
    diag=k4+.5*alpha*k2;diag[N,N]=1
    c=np.zeros((H,H),dtype=complex);c[N,N]=1
    b=(1j*alpha*y*chi(c)).ravel()
    J=LinearOperator((H*H,H*H),matvec=L,dtype=complex)
    Jp=LinearOperator((H*H,H*H),matvec=lambda a:a/diag.ravel(),dtype=complex)
    count=[0]
    def step(x):count[0]+=1
    t,info=cg(J,b,M=Jp,rtol=5e-10,maxiter=400,callback=step)
    assert info==0,(N,alpha,info)
    t=t.reshape((H,H));t[N,N]=0
    vx=1j*x*t;vy=1j*y*t+c
    drag=(np.vdot(vx,chi(vx))+np.vdot(vy,chi(vy))).real
    upper=np.sum(k4*abs(t)**2)+alpha*drag
    M=2*N
    chi2=chi_builder(N,M); tx,ty=chi2(vx),chi2(vy)
    x2=2*pi*np.arange(-M,M+1)[:,None];y2=x2.T
    k4b=(x2*x2+y2*y2)**2
    defect=-1j*alpha*(x2*tx+y2*ty)
    defect[M-N:M+N+1,M-N:M+N+1]+=k4*t
    k4b[M,M]=1
    measured=np.sum(abs(defect)**2/k4b)
    tail=alpha**2*max(0,drag-(np.sum(abs(tx)**2)+np.sum(abs(ty)**2)))/(2*pi*(M+1))**2
    lower=upper-measured-tail
    scale=pi*alpha/(2*log(alpha))
    assert lower>0 and 0<upper<=alpha/2+.0001
    rel=(upper-lower)/upper
    print(f'{N:3d} {alpha:8.0f} {count[0]:3d}  {1/upper:.9g}  {1/lower:.9g}  {scale/upper:.6g}  {scale/lower:.6g}  {rel:.5g}',flush=True)
print('N alpha iters mobility_lo mobility_hi normalized_lo normalized_hi residual_gap_fraction',flush=True)
for N,alpha in ((16,32),(32,256),(48,2048),(80,16384),(112,65536),(176,262144)):
    run(N,alpha)
