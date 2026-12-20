from fractions import Fraction as F
M=F(1,100); eta=F(1,10_000)
# Choose m=10 cells so that h^2=eta/M on the unit scaling interval.
m=10; h=F(1,m)
assert h*h==eta/M
assert M*h==eta/h==F(1,1000)
# At the same scaling mode k=10 the chemical difference is below the label scale.
assert M/(m*m)==eta and M/m==F(1,1000)
print("Poincare bias and slope-noise error balance at h=sqrt(eta/M)")
print("mode-phase alias gives M/n profile error at M/n^2 DC perturbation")
