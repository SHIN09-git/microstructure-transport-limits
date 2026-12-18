from math import log
for logm in (12,24,48,96):
    m=2.0**logm
    c=.001
    s=c*m*log(log(m))
    lam=.02*log(m)
    y_list=s/lam
    joint_list=s/.001
    assert 0<y_list<m and 0<joint_list<m*m
    print(logm,round(log(m/y_list),6),round(log(m*m/joint_list),6))
