"""Find periodic trial fields. Nothing in this file has to solve to certified accuracy."""
import numpy as np
from scipy.fft import irfftn, rfftn
from numba import njit
from check10 import material


def grid(k, m):
    b = np.zeros((10,)*3)
    b[tuple(zip(*material("iso10")[k]))] = 1
    return np.kron(b, np.ones((m,)*3))


@njit
def stiffness(a, u, affine):
    """Q1 cell stiffness. Each vertex couples to the four at Hamming distance >= 2."""
    n = u.shape[0]
    y = np.zeros_like(u)
    for i in range(n):
        I = (i+1) % n
        for j in range(n):
            J = (j+1) % n
            for k in range(n):
                K = (k+1) % n
                x0, x1, x2, x3 = u[i,j,k], u[i,j,K], u[i,J,k], u[i,J,K]
                x4, x5 = u[I,j,k]+affine, u[I,j,K]+affine
                x6, x7 = u[I,J,k]+affine, u[I,J,K]+affine
                m = a[i,j,k]/12
                y[i,j,k] += m*(4*x0-(x3+x5+x6+x7))
                y[i,j,K] += m*(4*x1-(x2+x4+x6+x7))
                y[i,J,k] += m*(4*x2-(x1+x4+x5+x7))
                y[i,J,K] += m*(4*x3-(x0+x4+x5+x6))
                y[I,j,k] += m*(4*x4-(x1+x2+x3+x7))
                y[I,j,K] += m*(4*x5-(x0+x2+x3+x6))
                y[I,J,k] += m*(4*x6-(x0+x1+x3+x5))
                y[I,J,K] += m*(4*x7-(x0+x1+x2+x4))
    return y


def cg(apply, pre, r, tol=1.e-5):
    x = np.zeros_like(r)
    z = pre(r)
    p = z.copy()
    s0 = s = (r*z).sum()
    if s == 0:
        return x
    for _ in range(300):
        y = apply(p)
        step = s/(p*y).sum()
        x += step*p
        r -= step*y
        z = pre(r)
        ns = (r*z).sum()
        if ns < s0*tol**2:
            break
        p = z+(ns/s)*p
        s = ns
    return x


def symbols(n):
    cos = np.cos(np.arange(n)*(2*np.pi/n))
    v = [cos[:,None,None], cos[None,:,None], cos[None,None,:n//2+1]]
    mass = [(2+u)/3 for u in v]
    d0 = sum(2*(1-u)/m for u, m in zip(v, mass))
    d0[0,0,0] = 1
    return d0, mass


def poisson(n):
    d0, mass = symbols(n)
    inv = (1/d0)/mass[0]/mass[1]/mass[2]
    inv[0,0,0] = 0
    return lambda u: irfftn(rfftn(u)*inv)


def primal(a):
    b = -stiffness(a, np.zeros_like(a), 1.)
    return cg(lambda u: stiffness(a, u, 0.), poisson(len(a)), b)


def mass_rt(a, v):
    out = []
    for i in range(3):
        r = v[i]
        left = np.roll(r, 1, i)
        out.append((a*(2*r+left)+np.roll(a*(2*left+r), -1, i))/6)
    return np.asarray(out)


def difference(n):
    w = 1-np.exp(-2j*np.pi*np.arange(n)/n)
    return [w[:,None,None], w[None,:,None], w[None,None,:n//2+1]]


def rt_project(n):
    """Unit-coefficient RT0 mass inverse restricted to zero divergence."""
    d0, mass = symbols(n)
    w = difference(n)
    iw = [u/m for u, m in zip(w, mass)]

    def apply(r):
        j = [rfftn(t) for t in r]
        c = (iw[0]*j[0]+iw[1]*j[1]+iw[2]*j[2])/d0
        return np.array([irfftn((j[i]-w[i].conj()*c)/mass[i]) for i in range(3)])
    return apply


def stream(v):
    """Store a mean and a periodic vector potential for a face flux."""
    w = difference(len(v[0]))
    d = 2*(np.real(w[0])+np.real(w[1])+np.real(w[2]))
    d[0,0,0] = 1
    j = [rfftn(t) for t in v]
    q = []
    for k in range(3):
        l, r = (k+1) % 3, (k+2) % 3
        q.append(irfftn((w[r].conj()*j[l]-w[l].conj()*j[r])/d))
    return np.array(q), v.mean(axis=(1,2,3))


def dual(a):
    n = len(a)
    r = np.zeros((3,n,n,n))
    r[0] = 1
    ra = 1/a
    return stream(cg(lambda j: mass_rt(ra, j), rt_project(n), r))


def source_rt(b, u):
    """Linear functional j -> <b grad(u), j> on face fields."""
    out = []
    for k in range(3):
        v = np.roll(u, -1, k)-u
        for t in [(k+1) % 3, (k+2) % 3]:
            v = (v+np.roll(v, -1, t))/2
        v *= b
        out.append((v+np.roll(v, -1, k))/2)
    return np.array(out)


def source_q1(b, flux):
    """Linear functional u -> <b flux, grad(u)> on periodic Q1 nodes."""
    out = np.zeros_like(b)
    for k, j in enumerate(flux):
        v = b*(j+np.roll(j, 1, k))/2
        for t in [(k+1) % 3, (k+2) % 3]:
            v = (v+np.roll(v, 1, t))/2
        out += np.roll(v, 1, k)-v
    return out


def weak_fields(k, m, nodes, lam=0.5, polarity=1):
    """Approximate the two orthogonal pieces of B e_x and residual fields."""
    b = polarity*(2*grid(k, m)-1)
    n = len(b)
    solve, proj = poisson(n), rt_project(n)
    g = solve(stiffness(b, np.zeros_like(b), 1.))
    rhs = np.zeros((3, n, n, n))
    rhs[0] = (b+np.roll(b, -1, 0))/2
    s = proj(rhs)
    us, vs = [g], [stream(s)]
    rhs = (1-lam)*stiffness(b, g, 0.)-lam*source_q1(b, s)
    fixed = lam*mass_rt(b, s)
    fixed[0] -= lam
    del s
    for t in nodes:
        a = 1+float(t)*b
        h = cg(lambda u: stiffness(a, u, 0.), solve, rhs.copy())
        q = proj(fixed-source_rt(b, (1-lam)*g-float(t)*h))
        us.append(h)
        vs.append(stream(q))
    return us, vs
