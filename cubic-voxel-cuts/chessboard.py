"""Two interval sums for the subleading cubic checkerboard coefficient."""

from flint import arb as R, ctx

ctx.prec = 160
pi = R.pi()


def accelerated(m=20):
    t = R(3) / 2
    beta = (t.zeta(R(1) / 4) - t.zeta(R(3) / 4)) / 4**t
    lattice = 4 * t.zeta() * beta
    odd = (1 - 2 ** (-t)) * lattice / 8 - (1 - 2 ** (-2 * t)) * R(3).zeta() / 2
    shift = R(0)
    for i in range(1, m + 1):
        for j in range(1, m + 1):
            r = R(4 * i * i + (2 * j - 1) ** 2).sqrt()
            shift += (1 - (pi * r / 2).tanh()) / r**3
    tail = 2 * (-pi * (2 * m + 1)).exp() / ((2 * m + 1) ** 2 * (1 - (-2 * pi).exp()))
    return 6 + 128 * (odd - shift - R(0).union(tail)) / pi**3


def direct(m=320):
    # No zeta functions. Group the omitted pairs by max(i,j).
    total = R(0)
    for i in range(1, m + 1):
        for j in range(1, m + 1):
            r = R(4 * i * i + (2 * j - 1) ** 2).sqrt()
            total += (pi * r / 2).tanh() / r**3
    tail = R(1) / (2 * (2 * m - 1))
    return 6 + 128 * (total + R(0).union(tail)) / pi**3


def square(i, m=192):
    # Integral of W from the inhomogeneous zero-Dirichlet solution 1-U_2.
    k = 2 * i * pi
    nums = range(1, 2 * m, 2)
    val = R(0)
    for n in nums:
        for j in nums:
            val += 1 / (R(n * n * j * j) * (k * k + pi * pi * (n * n + j * j)))
    tail = R(1) / (12 * (2 * m) ** 3)
    u2 = 1 - 64 * k * k / pi**4 * (val + R(0).union(tail))
    return 4 * (k / 2).tanh() / k - u2


def side(i, m=4096):
    # Same integral from the four sides separately.
    total = R(0)
    for n in range(1, 2 * m, 2):
        lam = pi * R(4 * i * i + n * n).sqrt()
        total += (lam / 2).tanh() / lam**3
    tail = 1 / (2 * pi**3 * (2 * m) ** 2)
    return 32 * (total + R(0).union(tail))


def check():
    c = accelerated()
    assert R("6.84177970772002837279") < c < R("6.84177970772002837280")
    print("c0", c.str(34))
    slow = direct()
    assert slow.contains(c) and R("6.83") < slow < R("6.85")
    print("direct", slow.lower().str(10), slow.upper().str(10))
    for j in (1, 2, 3, 5, 8):
        a, b = square(j), side(j)
        assert a.overlaps(b) and a > 0 and b > 0
        assert a.rad() < R("1e-5") and b.rad() < R("1e-8")
        print(j, a.str(10), b.str(10))
    print("Mode and whole-series cross-checks passed.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    check()
