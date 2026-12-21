import numpy as np
from math import pi,log
def endpoint_matrix(npanel,modes):
 c=np.array([0.18,1.82,3.60,5.15]); width=np.array([.90,1.10,.82,1.02]); z=np.array([.08,.21,.15,.34])
 th=np.concatenate([np.linspace(x-w/2+w/(2*npanel),x+w/2-w/(2*npanel),npanel) for x,w in zip(c,width)])
 h=np.repeat(width/npanel,npanel)
 n=np.arange(1,modes+1,dtype=float)
 X=np.exp(1j*th[:,None]*n)*np.sinc(h[:,None]*n/(2*pi))/np.sqrt(n)[None,:]
 K=(X@X.conj().T).real/pi
 for j,hh in enumerate(h):K[j,j]+=z[j//npanel]/hh
 E=np.repeat(np.eye(4),npanel,axis=0)
 I=np.vstack([-np.ones((1,3)),np.eye(3)])
 A=np.block([[K,-E],[E.T,np.zeros((4,4))]])
 sol=np.linalg.solve(A,np.vstack([np.zeros((len(h),3)),I]))[:len(h)]/h[:,None]
 rows=np.array([j for i in range(4) for j in (i*npanel,(i+1)*npanel-1)])
 return np.linalg.svd(sol[rows],compute_uv=False)
for num,m in ((12,1024),(24,2048)):
 s=endpoint_matrix(num,m)
 assert s[-1]>.25
 print(f"wide-arc Galerkin check: {num} panels/electrode, endpoint rank 3")
for delta in (1e-5,1e-7):
 z=1-delta; q=-(log(1+z)-log(1-z))/(pi*z*log(delta))
 assert .31<q<.35
print("step-flux explicit harmonic gradient shows the predicted logarithmic endpoint sign")
