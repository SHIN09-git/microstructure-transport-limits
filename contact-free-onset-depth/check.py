from cmath import sqrt, exp, tanh
from math import log

N,T=2+3j,5+3j
q,beta=sqrt(T/N),sqrt(N*T)
D,gamma,zc=.12,1.2,.03+.01j

def defect(k,M):
    load=sqrt(N*(T+2))
    for j in range(M-1,-1,-1):
        t=T+2*((j+.5)/M)**gamma
        b=sqrt(N*t)
        w=tanh(k*sqrt(t/N)/M)
        load=b*(load+b*w)/(b+load*w)
    r=(load-beta)/(load+beta)*exp(-2*k*q*D)
    return (2/beta)*r/(1+r)
def Z(k,M):
    return zc+(1/beta-defect(k,M))/k
def estimate(k,M):
    vals=[Z(k*(2**j),M) for j in range(4)]
    l=[log(abs(1/beta-2*k*2**j*(vals[j]-vals[j+1]))) for j in range(3)]
    d1,d2=l[1]-l[0],l[2]-l[1]
    return -(d2-d1)/(2*k*q.real),(d2-2*d1)/log(2)
for k in [4,8,12,16]:
    u=estimate(k,8192);v=estimate(k,16384)
    assert max(abs(a-b) for a,b in zip(u,v))<2e-4
    print("k",k,"depth",format(v[0],".6f"),"onset exponent",format(v[1],".6f"))
assert abs(v[0]-D)<1e-4 and abs(v[1]-gamma)<.02
print("double-grid reproducibility only, not the proof or an experimental estimate")
