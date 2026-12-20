from fractions import Fraction as F
# t=e^(-gamma0(u-u_eq)) with three base inverse-current slopes.
for t in [F(1,2),F(1,3),F(2,3)]:
    S=1+2*t**3+3*t**7
    new=S+S*t
    assert S/(1-t)==new/(1-t*t)
    assert len({0,3,7,1,4,8})==6
    print("DC alias",t,S/(1-t))
for R in [F(3,2),F(2),F(5,2)]:
    theta=F(1,5)
    H=[F(4,3)+F(11,7)/(theta*R**j-1) for j in range(4)]
    cross=(H[2]-H[0])*(H[3]-H[1])/((H[1]-H[0])*(H[3]-H[2]))
    assert cross==R+2+1/R
    assert (cross-2)**2-4==(R-1/R)**2
    print("quarter-grid ratio",R,cross)
print("two-state-count ambiguity and four-bias calibration verified")
