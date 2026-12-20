from fractions import Fraction as F

for n in (4, 8, 16, 32, 64, 128, 256, 512):
    q = F(3, 2)
    primitive = lambda x: x**(1-n) / (1-n)
    integral = 2*(primitive(q)-primitive(F(1)))
    assert integral == F(2, n-1)*(1-q**(1-n))
    assert 1 < n*integral < 3
    assert 0 < 2-F(n)*integral if n == 4 else 2 < F(n)*integral
    print(f'n={n}: closed integral equals primitive; 1 < n I_n < 3')
