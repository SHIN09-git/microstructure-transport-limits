from fractions import Fraction as F
# SPD representative two-variable core matrix, mean and one lateral mode:
# Q=3 d²+2 d*z+2 z²; S=4 z², 2I=2.
# R=max 2d-beta*Q-S. Exact elimination in two independent orders.
for beta in [F(1,100),F(1),F(100)]:
    R=1/(3*beta-beta**2/(4+2*beta))
    Rl=1/(3*beta)
    # mean complete-square: leftover curvature 2-1/3=5/3,
    # and new linear coefficient -2/3 in the lateral mode.
    assert R==Rl+F(1,9)/(4+F(5,3)*beta)
    assert R>Rl and beta*R<F(2,5)
    print(beta,R,R-Rl,beta*R)
# small beta lateral gain ->1/36; large beta Neumann energy ->2/5.
assert F(1,9)/4==F(1,36)
assert F(1,3)+F(1,9)/F(5,3)==F(2,5)
print("mode-model endpoints: 1/36, 2/5")
