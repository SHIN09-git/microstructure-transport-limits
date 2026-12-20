from fractions import Fraction as F
for N in range(2,16):
    J,l,k=2,2,6
    envelope=J*(N-1)+l*N
    assert k*N-envelope>N
    assert len(set(n for n in range(k*N-envelope,k*N+envelope+1) if 0<=n<=N))==0
print('Fourier-packet low-order cancellation degree verified for 14 finite N')
for p in map(F,('5/4','3/2','2','3')):
    q=(p+1)/2
    assert min(1,2*(q-1))==min(1,p-1)
    print('physical moment',p,'logarithmic exponent',min(1,p-1))
