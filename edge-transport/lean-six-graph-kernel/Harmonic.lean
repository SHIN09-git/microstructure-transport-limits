import Bridge
namespace SixDistance
open FiniteConductance

-- Low material is 1/R. The mixed edge has harmonic conductance 2/(R+1).
-- Every integer numerator and reciprocal below uses denominator C R.
def C (R : Int) := 2*R*(R+1)
def hWeight (b : Bool) (R : Int) (i d : Nat) : Int :=
  let j := advance i d
  if high b i && high b j then C R
  else if high b i || high b j then 4*R
  else 2*(R+1)
def hInverse (b : Bool) (R : Int) (i d : Nat) : Int :=
  let j := advance i d
  if high b i && high b j then C R
  else if high b i || high b j then R*(R+1)*(R+1)
  else C R*R

theorem Cp {R : Int} (h : 0 < R) : 0 < C R := by
  unfold C
  exact Int.mul_pos (Int.mul_pos (by decide) h) (by omega)

theorem hWeights (b : Bool) (R : Int) (h : 0 < R) (i d : Nat) :
    0 < hWeight b R i d ∧ hWeight b R i d * hInverse b R i d = C R * C R := by
  unfold hWeight hInverse
  cases h0 : high b i <;> cases h1 : high b (advance i d) <;>
    simp [*] <;>
    first | exact Cp h | (constructor <;> first | omega | (unfold C; grind))

theorem harmonicLower (f p : Nat → Int) (e : Array Int) (phi : Nat → Int)
    (R : Int) (hp : 0 < R) (hv : sites.all (checkVertex f p e) = true) :
    C R * sumBy sites (dualRow f e) ≤
      sumBy (graphEdges (hWeight false R) (hInverse false R) f e) (primal phi) := by
  apply supportedLower _ _ _ _ _ _ _ (Cp hp) hv
  · intro i _ d _
    exact hWeights false R hp i d
  · intro i _ d _ hi hj
    simp [hInverse,hi,hj]

theorem harmonicUpper (f p : Nat → Int) (e : Array Int)
    (R : Int) (hv : sites.all (checkVertex f p e) = true) :
    sumBy (graphEdges (hWeight true R) (hInverse true R) f e) (primal p) ≤
      (2*(R+1)) * sumBy sites (primalRow p e) := by
  apply supportedUpper _ _ _ _ _ _ hv
  intro i _ d _ hh
  cases h0 : high true i <;> cases h1 : high true (advance i d) <;>
    simp [h0,h1,hWeight,upperWeight] at hh ⊢ <;> omega

#print axioms harmonicLower
#print axioms harmonicUpper
end SixDistance
