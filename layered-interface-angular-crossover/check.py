import math

def solve(eps, lam):
    def local(j, a):
        lo, hi = 0.0, (lam + 2.0) / eps + 5
        for _ in range(85):
            y = (lo + hi) / 2
            lcosh = y + math.log1p(math.exp(-2*y)) - math.log(2)
            logf = math.log(a) - lam + math.log(math.tanh(y)) + eps*lcosh
            if logf < j:
                lo = y
            else:
                hi = y
        y = (lo + hi) / 2
        lcosh = y + math.log1p(math.exp(-2*y)) - math.log(2)
        q = math.exp(y-lam/eps) * (-math.expm1(-2*y))/2
        z = (1+eps)*a*math.exp(-lam+(eps-1)*lcosh)
        return q, z
    lo, hi = -2.0, math.log(4)+1
    for _ in range(75):
        j = (lo + hi) / 2
        if sum(local(j, a)[0] for a in (1, 4)) < 2:
            lo = j
        else:
            hi = j
    qz = [local((lo+hi)/2, a) for a in (1,4)]
    assert abs(sum(q for q,z in qz)-2) < 1e-8
    return sum(z for q,z in qz)/2

for lam in (0.3, 0.7, 1.1):
    h = math.sqrt((4*math.exp(-lam))**2-1)/2
    h1 = solve(0.01, lam)
    h2 = solve(0.005, lam)
    assert abs(h2-h) < abs(h1-h) < .08
    print('below the cutoff: two refinements approach the explicit limit')
for lam in (1.75, 2.0):
    d = solve(0.005, lam)
    assert abs(.005*math.log(d) - (math.log(4)-lam)) < .02
    print('above the cutoff: log-scaled slope is within .02 of its limit')
