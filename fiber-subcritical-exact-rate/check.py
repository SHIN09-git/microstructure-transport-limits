
import math
def opt_fixed(a,b,m,T):
    w=b-a
    if T<=b*(m-1)/m:
        s=m*T/(m-1)
        v=math.log(w*m/T)-2+2*(m-1)*math.log(m/(m-1))
        return s,v
    if m/T<=1/(b-T):
        return T,math.log(w/(b-T))
    q=m*T
    s=q*b/(q+math.sqrt(q*(q-(m-1)*b)))
    r=T/s; p=m*(1-r)
    v=p*math.log(w*m/T)-2*m*(1-r+r*math.log(r))+(1-p)*math.log(w*m*T/s**2)
    return s,v
def integrate(a,b,m,T,s,terms=32768):
    ul=min(s,b); w=b-a
    h=(ul-T)/terms
    vals=(m*T/(T+(i+.5)*h)**2 for i in range(terms))
    z=h*sum(d*math.log(w*d) for d in vals)
    if b>s:
        z+=(b-s)*m*T/s**2*math.log(w*m*T/s**2)
    return z
a,b=1.,1.5; M=a/(b-a)
for m in [2.1,2.5,2.9,3.,3.1,4.,9.]:
    t=max(a,b*(m-1)/m)
    s,I=opt_fixed(a,b,m,t)
    assert abs(integrate(a,b,m,t,s)-I)<2e-9 and I>0
    assert min(opt_fixed(a,b,m,a+(b-a)*j/10000)[1] for j in range(10000))>=I-1e-9
    print(f"m={m:4.1f} trigger={t:.6f} contact={s:.6f} rate={I:.8f}")
for d in [.1,.05,.025,.0125]:
    I=opt_fixed(a,b,M+d,a)[1]
    print(f"delta={d:.4f}: I/delta^3={I/d**3:.7f}")
assert abs(opt_fixed(a,b,M+.0125,a)[1]/.0125**3-1/(12*M*M))<.0005
print("cubic limit:",f"{1/(12*M*M):.7f}")
