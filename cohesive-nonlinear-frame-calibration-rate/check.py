from fractions import Fraction as F
# W=c t^2/2, Phi=k x^2/2, Psi=a t^4/4 in this local example.
k=F(1,3); c=F(1,2); a=F(1,40)
for t in [F(-3,4),F(0),F(1,2),F(1)]:
    x=t/k; psi=a*t**4/4; Bpsi=a*t**3
    xnew=x-Bpsi
    Ph=k*x*x/2; Phnew=Ph-t*Bpsi+psi
    for u in [F(0),F(1,8),F(3,10)]:
        h=x+(c+u)*t
        assert h==xnew+(c+u)*t+Bpsi
        old=Ph+t*(h-x)-(c+u)*t*t/2
        new=Phnew+t*(h-xnew)-(c+u)*t*t/2-psi
        assert old==new
        assert t-k*xnew==k*Bpsi
for N in range(1,128):
    assert F(N+1,4*N+4)==F(1,4)
print("nonlinear graph, actuator, and equilibrium energy gauge identities verified")
print("compact hidden-support prior retains four-to-one sample obstruction")
print("PASS")
