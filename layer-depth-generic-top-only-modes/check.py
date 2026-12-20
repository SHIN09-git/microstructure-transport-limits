from fractions import Fraction as F
z=[1,2,1,2,1]; w=[1,1,2,2,2] # lengths in eighths; q=8 n log 2.
def recip(n):
    hs=[None]*6
    for i in range(4,-1,-1):
        tau=(1-F(1,2**(2*n*z[i]*w[i])))/(1+F(1,2**(2*n*z[i]*w[i])))
        if hs[i+1] is None:hs[i]=z[i]/tau
        else:hs[i]=z[i]*(hs[i+1]/z[i]+tau)/(1+(hs[i+1]/z[i])*tau)
    u=F(1); vals=[]
    for i in range(4):
        E=2**(n*z[i]*w[i])
        co=(E+F(1,E))/2; si=(E-F(1,E))/2
        u/=co+hs[i+1]/z[i]*si
        vals.append(u*u)
    return (hs[0]-1)/(hs[0]+1)*2**(2*n*w[0]),vals
def det(A):
    if len(A)==1:return A[0][0]
    return sum((-1)**i*x*det([row[:i]+row[i+1:] for row in A[1:]]) for i,x in enumerate(A[0]))
d=[abs(recip(i)[0]-F(1,3)) for i in (1,2,3,4)]
assert all(b<a for a,b in zip(d,d[1:]))
assert d[-1]<F(1,1000)
assert det([recip(i)[1] for i in (1,2,3,4)])!=0
print('four exact reflection errors decrease; final < 1/1000')
print('four chosen positive spatial modes have full tangent rank on the exact toy')
print('PASS')
