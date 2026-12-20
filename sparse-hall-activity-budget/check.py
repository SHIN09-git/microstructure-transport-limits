from math import log

for h in (.01,.05,.1):
    w=.01
    R=1+h
    K=[1.,1.,1.]
    L=[0.,0.,0.]
    for m in range(1,1801):
        for host,n in ((R,0),(1,2),(R,1),(1,2)):
            u=K[n]
            k_new=1/(w/u+(1-w)/host)
            L[n]+=log(k_new/u)
            K=[w*x+(1-w)*host for x in K]
            K[n]=k_new
        assert abs(L[0]-L[1])<2*h
        assert min(L[0],L[1])>.1*h*m and L[2]<0
        # normalized trace of cof(diag(X,Y,Z) diag(-1,1,-1))
        from math import exp
        trace=-exp(L[2]-L[0])+exp(L[2]-L[1])-1
        assert trace<-.9
    print(f'h={h:g}: 1800 cycles retain balanced gains and a negative normalized trace')
