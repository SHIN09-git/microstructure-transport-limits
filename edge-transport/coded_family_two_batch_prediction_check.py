from fractions import Fraction as Q
for j in (8,12,16):
    R=Q(1,2**j)
    r=R*R
    eta=r*r
    nx=32
    ny=nz=2**(j+4)
    assert (2*nx*(ny+nz))*R==2048
    assert (r+eta)> (r*R+eta)
    assert R/2-R/64>r and R/2+R/64<R
    print(j,'first-batch constant',2*nx*(ny+nz)*R,'scales A,B',r+eta,r*R+eta)
