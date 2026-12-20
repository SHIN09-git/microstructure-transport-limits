from fractions import Fraction as Q
# Expansion reciprocal using exact finite formal series in x=1/sqrt(s).
def reciprocal(p,n):
    y=[Q(1)/p[0]]
    for k in range(1,n):
        y.append(-sum(p[j]*y[k-j] for j in range(1,min(k+1,len(p))))/p[0])
    return y
z0,beta,K,R=Q(2,3),Q(3,7),Q(5,4),Q(2,5)
for q in (Q(0),Q(1),Q(7,3)):
    Zin=[R,z0,-z0*beta]
    adm=reciprocal(Zin,3)
    S=reciprocal([Q(1),Q(0),q*K+adm[0],adm[1],adm[2]],5)
    assert S==[1,0,-(q*K+1/R),z0/R**2,(q*K+1/R)**2-z0*beta/R**2-z0*z0/R**3]
    no_R=reciprocal([1,1/z0,q*K+beta/z0],3)
    assert no_R==[1,-1/z0,1/z0**2-q*K-beta/z0]
    print(f'q={q} both contact cases terms checked')
for Y,D in ((Q(1),Q(0)),(Q(1,3),Q(10,7)),(Q(13,3),Q(10,7))):
    H=[Q(1),-D/3,2*D**2/15]
    denom=[Y+D,D*H[1],D*H[2]]
    r=reciprocal(denom,3)
    s0=r[0];s1=r[1]+Y*r[0]
    assert s0==1/(Y+D) and s1==Y/(Y+D)+D**2/(3*(Y+D)**2)
    assert Q(1,3)<=s1<=1
print('PASS formal high-frequency and controlled thin-film correction algebra')
