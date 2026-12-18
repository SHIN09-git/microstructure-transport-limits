from fractions import Fraction as Q
for k in (8,12,20):
    R=Q(1,2**k)
    r=R**2
    nx=128
    ny=nz=2**(k+4)
    assert nx*ny*nz*r == nx*16**2
    # Conservative bounded off-stripe count and line-mean gap.
    f=8*R
    assert f<=Q(1,4)
    for p in (Q(0),Q(1,4),Q(49,100)):
        g=1-2*p
        assert 1-p>=Q(1,2)+g/4
        assert p+g*f<=Q(1,2)-g/4
    print(k,'Cartesian area order',nx*ny*nz*r,'off-stripe fraction bound',f)
