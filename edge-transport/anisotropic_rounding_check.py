import mpmath as mp
mp.mp.dps=70
M=mp.diag([mp.mpf(1)/3,mp.mpf(7)/5,mp.mpf(9)/7])
C=mp.matrix([[4,-1,-3],[-1,3,-2],[-3,-2,5]])
S=mp.diag([mp.sqrt(M[i,i]) for i in range(3)])
R=S**-1
v,Q=mp.eigsy(R*C*R)
assert abs(v[0])<mp.mpf('1e-65') and min(v[1],v[2])>0
z=mp.matrix([2,-3,5])
y=Q.T*S*z
g=(z.T*C*z)[0]
u=mp.matrix([1,1,1])
P=M-(M*u)*(u.T*M)/(u.T*M*u)[0]
p=(z.T*P*z)[0]
def modal(T,eps,bridge):
    s=0
    for i in [1,2]:
        omg=mp.sqrt(v[i]); x=eps*omg*T
        m=mp.coth(x) if bridge else mp.tanh(x)
        s+=y[i]**2 * eps*omg*m
    return s
eps=mp.mpf('1e-9')
T=mp.mpf('1e4')
assert abs(modal(T,eps,False)/(eps**2*T)-g)<mp.mpf('1e-6')
assert abs(T*modal(T,eps,True)-p)<mp.mpf('1e-6')
print("short gap / (eta*T) ->",mp.nstr(g,16))
print("short bridge * T ->",mp.nstr(p,16))
for ss in ("0.125","1","4","20"):
    s=mp.mpf(ss); T=s/eps
    low=modal(T,eps,False)/eps
    high=modal(T,eps,True)/eps
    sharp=sum(y[i]**2*mp.sqrt(v[i]) for i in (1,2))
    assert low<sharp<high
    d=mp.diag([0]+[eps*mp.sqrt(v[i])*mp.coth(s*mp.sqrt(v[i])) for i in (1,2)])
    D=S*Q*d*Q.T*S
    assert mp.norm(D*u)<mp.mpf('1e-60')
    assert all(D[i,j]<0 for i in range(3) for j in range(i))
    print(f"eps*T={ss}:",*[mp.nstr(p,12) for p in (low,sharp,high)])
