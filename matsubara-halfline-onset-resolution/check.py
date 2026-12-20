import cmath, math
for N in (16,64,256):
    nodes=[cmath.sqrt(-1j*(2*n-1)) for n in range(1,N+1)]
    def phase(y):
        # Near the first crossing use each factor's argument in its principal continuous neighborhood.
        return -math.sqrt(N)*y-8*math.atan(y)+sum(cmath.phase((v-1j*y)*(v.conjugate()-1j*y)/((v+1j*y)*(v.conjugate()+1j*y))) for v in nodes)
    lo,hi=0.,2/math.sqrt(N)
    assert phase(hi)<-math.pi/2
    for _ in range(50):
        m=(lo+hi)/2
        if phase(m)>-math.pi/2:lo=m
        else:hi=m
    root=(lo+hi)/2
    assert .002<N*root*root<1
    assert phase(root/2)>-math.pi/2 and phase(root*1.05)<-math.pi/2
print('paired square-root nodes: first signed boundary switch occurs at y of order N^-1/2')
print('squared coordinate gives onset separation of order N^-1 in the three synthetic cutoffs')
