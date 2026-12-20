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


def G(y):
    return (math.sqrt(max(0,1-y))+math.sqrt(max(0,16-y)))/2

for eps in (.02,.01,.005):
    J0=((1+4**(-1/eps))/2)**(-eps)
    E=16*(J0-1+eps*math.log(1/eps))
    for y in (1,1.01,2,4,8,15.8,16):
        l=max(math.log(y)/2, eps*math.log(1/eps))
        read=math.exp(l)*solve(eps,l)/(1+eps)
        assert G(y+E) <= read + 1e-10
        assert read <= G(y-E) + 16*eps**1.5
    for w in (eps**3,eps**2,eps,.5,.99):
        q=2.0
        j=q*math.sqrt(1-w*w)*w**(-eps)
        s=q*w**(1-eps)
        assert abs((j*j+s*s)/(q*q*w**(-2*eps))-1)<1e-12
    print('squared flux identity and horizontal envelope passed at seven locations')
