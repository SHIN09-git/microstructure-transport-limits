import Std

namespace D7Grid
def lineSide (k : Nat) : Nat := 16*2^k
-- After multiplying by the positive denominator 2^(2k).
theorem exact_query_count (k : Nat) :
    128 * lineSide k * lineSide k = 32768 * (2^k * 2^k) := by
  unfold lineSide
  grind
-- For p=a/b, high probability 1-p, compare to 1/2+g/4.
theorem onStripe (a b : Int) (h : 2*a ≤ b) :
    4*(b-a) ≥ 2*b+(b-2*a) := by omega
-- f=fNum/fDen is the noiseless off-stripe high fraction, g=1−2p.
-- The left is the scaled 4⋅(p+gf); the right is scaled 4⋅(1/2−g/4).
theorem offStripe (a b fNum fDen : Int) (hg : 2*a ≤ b)
    (hf : 4*fNum ≤ fDen) :
    4*(a*fDen+(b-2*a)*fNum) ≤ 2*b*fDen-(b-2*a)*fDen := by
  have h := Int.mul_nonneg (a := b-2*a) (b := fDen-4*fNum)
    (by omega) (by omega)
  have eq : (b-2*a)*(fDen-4*fNum) =
     (2*b*fDen-(b-2*a)*fDen) - 4*(a*fDen+(b-2*a)*fNum) := by grind
  omega
#print axioms exact_query_count
#print axioms onStripe
#print axioms offStripe
end D7Grid
