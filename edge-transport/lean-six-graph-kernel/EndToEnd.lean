import Blocks
import Harmonic
namespace SixDistance
open FiniteConductance

-- Fixed loads; the numerator is D*Q² times the energy before division
-- by volume and by squared loading norm. A is arbitrary trial potential.
def energy (b : Bool) (R : Int) (f : Nat → Int) (load : Array Int)
    (phi : Nat → Int) : Int :=
  sumBy (graphEdges (hWeight b R) (hInverse b R) f load) (primal phi)

theorem strictAxis12 (phi : Nat → Int) :
    100000*energy false 200000 flow0 e0 phi + C 200000*den 3 >
    12*(100000*energy true 200000 flow0 e0 potential0 + C 200000*den 3) := by
  have l := harmonicLower flow0 potential0 e0 phi 200000 (by decide) checked0.1
  have u := harmonicUpper flow0 potential0 e0 200000 checked0.1
  change C 200000*(sites.map (dualRow flow0 e0)).sum ≤ energy false 200000 flow0 e0 phi at l
  change energy true 200000 flow0 e0 potential0 ≤ 400002*(sites.map (primalRow potential0 e0)).sum at u
  rw [checked0.2.1] at l
  rw [checked0.2.2] at u
  simp only [C, den, Q] at l ⊢
  omega

theorem strictPlane12 (phi : Nat → Int) :
    100000*energy false 200000 flow1 e1 phi + C 200000*den 2 >
    12*(100000*energy true 200000 flow1 e1 potential1 + C 200000*den 2) := by
  have l := harmonicLower flow1 potential1 e1 phi 200000 (by decide) checked1.1
  have u := harmonicUpper flow1 potential1 e1 200000 checked1.1
  change C 200000*(sites.map (dualRow flow1 e1)).sum ≤ energy false 200000 flow1 e1 phi at l
  change energy true 200000 flow1 e1 potential1 ≤ 400002*(sites.map (primalRow potential1 e1)).sum at u
  rw [checked1.2.1] at l
  rw [checked1.2.2] at u
  simp only [C, den, Q] at l ⊢
  omega

theorem strictAxis60 (phi : Nat → Int) :
    energy false 1000000 flow0 e0 phi >
    60*energy true 1000000 flow0 e0 potential0 := by
  have l := harmonicLower flow0 potential0 e0 phi 1000000 (by decide) checked0.1
  have u := harmonicUpper flow0 potential0 e0 1000000 checked0.1
  change C 1000000*(sites.map (dualRow flow0 e0)).sum ≤ energy false 1000000 flow0 e0 phi at l
  change energy true 1000000 flow0 e0 potential0 ≤ 2000002*(sites.map (primalRow potential0 e0)).sum at u
  rw [checked0.2.1] at l
  rw [checked0.2.2] at u
  simp only [C] at l
  omega

theorem strictPlane60 (phi : Nat → Int) :
    energy false 1000000 flow1 e1 phi >
    60*energy true 1000000 flow1 e1 potential1 := by
  have l := harmonicLower flow1 potential1 e1 phi 1000000 (by decide) checked1.1
  have u := harmonicUpper flow1 potential1 e1 1000000 checked1.1
  change C 1000000*(sites.map (dualRow flow1 e1)).sum ≤ energy false 1000000 flow1 e1 phi at l
  change energy true 1000000 flow1 e1 potential1 ≤ 2000002*(sites.map (primalRow potential1 e1)).sum at u
  rw [checked1.2.1] at l
  rw [checked1.2.2] at u
  simp only [C] at l
  omega

#print axioms strictAxis12
#print axioms strictPlane12
#print axioms strictAxis60
#print axioms strictPlane60
end SixDistance
