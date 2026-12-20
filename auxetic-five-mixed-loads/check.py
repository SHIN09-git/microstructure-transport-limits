from fractions import Fraction as F
for k in [10,20,40,80]:
    tau=F(1,k); eps=tau*tau
    V=1+tau*tau/eps
    assert V==2
    # Eigenvalue floor at a sample strictly feasible rank-one downdate.
    lam=-F(49,100)
    assert 1+lam*V>0
    # Outside the readout row, positive updates have a linear tilt.
    # The smallest positive denominator bound in d=3 uses 1/sqrt(3)<3/5.
    assert F(1,3)-F(1,2)*(F(3,5)+tau)**2>F(1,20)
    for t in (F(0),eps,eps/2,tau/2,tau):
        assert (eps+t)/(eps+t+t*t/eps)>=tau/2
    print("epsilon",eps,"rank-one threshold",F(-1,2))
print("tilted-hyperplane scale inequalities verified")
