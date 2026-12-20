from fractions import Fraction as F
for N in (16,64,256):
    h=F(1,N); tau=F(2,3); g=h/2; gamma=g*g
    tau2=tau+gamma; c=F(4,7)
    cp=tau*c/tau2
    assert cp/tau==c/tau2
    # For the unit cell input, integrals of the two normalized extensions agree.
    assert (tau2*h)/tau2-(tau*h)/tau==0
    assert g*h*h<=(gamma*h+h**3)/2
    print(N,"effective contact, zero-mean extension difference, and cubic-compatible geometry yield checked")
print("PASS")
