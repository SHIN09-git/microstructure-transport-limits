from fractions import Fraction as F
# A symmetric contrast-coordinate band, z0=1/3 and halfwidth 1/10.
# At ξ(z0)=0 and odd m, T_m(0)=0 and |T'_m(0)|=m.
z=F(1,3); slope=10
p,q=F(1),F(0); u,v=F(0),F(1)
for m in range(1,16):
    if m%2:
        assert q==0 and abs(v)==m
        dp=2*z*q+z*z*slope*v
        assert abs(dp)==F(10*m,9)
        delta=F(1,100**m)
        exp_gap=2*delta*(1-z*z)/4*abs(dp)
        assert exp_gap==F(40,81)*m*delta
        print(m, abs(dp),exp_gap)
    p,q=q,-p
    u,v=v,2*p-u
print("central polynomial derivative and power gap verified")
