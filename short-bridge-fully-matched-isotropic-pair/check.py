from fractions import Fraction as Q
# A normalized sign-bookkeeping model, not constants for the continuum PDE.
sig = Q(1, 10**8)
g = Q(1, 10**3)
h = g*g
eta = h*g
assert h*h/(g*g) == eta/g == h
T = 3*sig
# Weak residual bracket: upper main penalty +2 sig² versus auxiliary -5 sig².
Fw_low, Fw_high = -11*sig**2, -3*sig**2
assert Fw_low < Fw_high < 0
# Choose M_s first; sample upper-face terms -25 sig²+625 sig⁴.
strong_high = -25*sig**2+625*sig**4
assert strong_high < Fw_low
assert -sig**2 > Fw_high
# At the chosen example g, comparison above only checks symbolic sign constants,
# not a numerical h threshold for an actual cell.
top_aux = 50*sig**2
tleft,tright = T-70*sig**2,T+70*sig**2
assert tleft+top_aux < T-2*sig**2 < T+11*sig**2 < tright
assert (5*Q(1,100)/9)*tleft > 625*sig**4
print("weak: F<0, short-gap h and eta/g balanced")
print("strong: r-face F signs, t-face k signs, separate gamma sign")
print("normalized algebra only; no PDE or physical threshold certified")
