from fractions import Fraction as F
def diag(R,dl,dr):
    return 1/(dl+1/(R+1/dr)),1/(dr+1/(R+1/dl))
m=diag(F(1),F(1),F(1))
mt=diag(F(4,5),F(3,4),F(15,8))
assert mt[0]==m[0]
assert mt[1]==F(16,25)*m[1]!=m[1]
mean=F(1,4); f=F(1,100)
assert mean*(1-mean)==(1-mean)*mean
assert (1-mean)+f!=1-(mean+f)
print("left chemical self data match; right DC self rescales by 16/25")
print("complementary means with unchanged centered profile are not a rail exchange")
