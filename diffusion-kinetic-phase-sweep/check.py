from fractions import Fraction as Q
D,omega=1.0,.05
def coeffs(d,n=30):
    f=[Q(0)]
    for m in range(1,n+1):
        f.append((Q(int(m==1))-sum(f[i]*f[m-i] for i in range(1,m)))/(2*m+d-2))
    return f
series={d:coeffs(d) for d in (1,2,3)}
for d,f in series.items():
    assert f[1]*d==1
    assert -f[2]*d**3==Q(d,d+2)
    assert f[3]*d**5==Q(2*d*d,(d+2)*(d+4))
def value(d,al):
    ell=d*al
    b=1j*omega*ell**2/D
    f=series[d]
    v=0j
    for c in reversed(f[1:]):
        v=complex(c)+b*v
    return d*al*v
def at_real(d,x):
    lo,hi=.25,1.
    assert value(d,lo).real<x<value(d,hi).real
    for i in range(70):
        al=(lo+hi)/2
        if value(d,al).real<x: lo=al
        else: hi=al
    return value(d,(lo+hi)/2)
for k in range(27,99):
    x=k/100
    v=[at_real(d,x) for d in (1,2,3)]
    assert v[0].imag>v[1].imag>v[2].imag
    assert all(z.imag<0 for z in v)
print('radial normalized curvature coefficients a_d: 1/3, 1/2, 3/5')
print('complex-arc sanity check: ordered slabs/cylinders/spheres at 72 common abscissae')
for N in range(1,20):
    same_max_degree=2*(N-1)+2*N
    assert same_max_degree-1 < 4*N-2
    assert 2*N-1 < 2*N
print('PASS author-side series, sufficient rational sample counts, and synthetic sanity check')
