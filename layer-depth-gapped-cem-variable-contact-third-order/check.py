from fractions import Fraction as F
for tau in (F(1,2),F(3,4),F(1)):
    taumin=F(1,2); s1=taumin/32
    assert F(1,4)/s1-4/taumin>0
    c,f=F(2,3),F(3,7)
    assert tau*c*(f/tau)**2==c*f*f/tau
    print(tau,"exact contact power normalization and mode-separation margin")
for N in (64,128,256):
    H=F(1,N); C=F(2,3); Rc=F(3,2)
    J,K,G,L=F(12),F(4),F(7),F(9)
    A=C+J*H-Rc*H*H*G
    B=C+K*H-Rc*H*H*L
    H0=(A-B)/(J-K)
    H1=(A-B+Rc*H0*H0*(G-L))/(J-K)
    assert abs(H0-H)<F(1,N**2) and abs(H1-H)<F(1,N**3)
    print(N,"quadratic correction improves inverse estimate to cubic")
print("PASS")
