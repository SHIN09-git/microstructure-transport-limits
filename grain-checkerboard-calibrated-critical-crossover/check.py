
import math
for k in [2.,(1+math.sqrt(2))**2,9.,25.]:
    l=4/math.pi*math.atan(1/math.sqrt(k)); al=l*math.pi/4
    i1=(k*math.sin(al)+math.sqrt(k)*(1-math.cos(al)))/l
    i2=k*math.pi/4
    assert abs(i1-math.sqrt(k)/l)<1e-12
    a_lo=1/math.cos(al); a_hi=2**(l/2)*i1/i2
    lo=a_lo*a_lo*k*k*l*l/(k+1); hi=a_hi*a_hi*k*k*l*l/(k+1)
    assert abs(lo-k*l*l)<1e-12
    assert abs(hi-2**l*16*k/(math.pi**2*(k+1)))<1e-12 and lo<hi
    if abs(l-.5)<1e-12:
        assert 1.457106<lo and hi<1.956888
        print(f"critical prefactor: analytical bounds {lo:.9f}, {hi:.9f}")
for z in [-2,-1,0,1,2]:
    shape=-math.expm1(-z)/z if z else 1.
    assert shape>0
    print(f"z={z:+d}: crossover factor {shape:.7f}")
print("normalization and comparison integrals PASS")
