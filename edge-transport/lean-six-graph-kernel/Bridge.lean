import Topology
namespace SixDistance
open FiniteConductance

theorem edgeMem (w iw : Nat → Nat → Int) (f : Nat → Int) (e : Array Int) (ed : Edge)
    (h : ed ∈ graphEdges w iw f e) :
    ∃ d ∈ dirs, ∃ i ∈ sites, ed = ⟨i, advance i d, Q*e[d]!, q f i d, w i d, iw i d⟩ := by
  have ⟨d,hd,hm⟩ := List.mem_flatMap.mp h
  have ⟨i,hi,he⟩ := List.mem_map.mp hm
  exact ⟨d,hd,i,hi,he.symm⟩

-- The A graph can have any strictly positive rational low and mixed weights.
-- Their reciprocal never contributes where the actual trial current is zero.
theorem supportedLower (w iw : Nat → Nat → Int) (f p : Nat → Int) (e : Array Int)
    (phi : Nat → Int) (D : Int) (hD : 0 < D)
    (hv : sites.all (checkVertex f p e) = true)
    (hw : ∀ i ∈ sites, ∀ d ∈ dirs, 0 < w i d ∧ w i d * iw i d = D*D)
    (hon : ∀ i ∈ sites, ∀ d ∈ dirs,
      high false i = true → high false (advance i d) = true → iw i d = D) :
    D*sumBy sites (dualRow f e) ≤ sumBy (graphEdges w iw f e) (primal phi) := by
  have hs : ∀ i ∈ sites, (dirs.map (fun d => q f (retreat i d) d - q f i d)).sum = 0 ∧
      ∀ d ∈ dirs, (high false i = true ∧ high false (advance i d) = true) ∨ q f i d = 0 := by
    intro i hi
    have h := List.all_eq_true.mp hv i hi
    simp only [checkVertex, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, Bool.or_eq_true] at h
    exact ⟨h.1, fun d hd => (h.2 d hd).1⟩
  have hdiv : ∀ v ∈ sites, div (graphEdges w iw f e) v = 0 := by
    intro v hh
    rw [divRow w iw f e hh]
    exact (hs v hh).1
  have hedge : ∀ ed ∈ graphEdges w iw f e, ed.tail ∈ sites ∧ ed.head ∈ sites := by
    intro ed hed
    obtain ⟨d,hd,i,hi,rfl⟩ := edgeMem w iw f e ed hed
    exact ⟨hi, by simpa [sites] using (advance_bound (i := i) hd)⟩
  have hweight : ∀ ed ∈ graphEdges w iw f e, 0 < ed.weight ∧ ed.weight*ed.inverseWeight=D*D := by
    intro ed hed
    obtain ⟨d,hd,i,hi,rfl⟩ := edgeMem w iw f e ed hed
    exact hw i hi d hd
  have hweak := weakDuality sites (graphEdges w iw f e) phi D hD
    List.nodup_range hedge hdiv hweight
  have heq : sumBy (graphEdges w iw f e) (dual D) = D*sumBy sites (dualRow f e) := by
    rw [sumEdges, sumBy_comm dirs sites, ← sumBy_scale]
    apply congrArg List.sum
    apply List.map_congr_left
    intro i hi
    change sumBy dirs _ = D*sumBy dirs _
    rw [← sumBy_scale]
    apply congrArg List.sum
    apply List.map_congr_left
    intro d hd
    change 2*D*q f i d*(Q*e[d]!) - iw i d*q f i d*q f i d =
      D*(2*Q*e[d]!*q f i d - q f i d*q f i d)
    rcases (hs i hi).2 d hd with h | h
    · rw [hon i hi d hd h.1 h.2]
      grind
    · simp [h]
  rwa [heq] at hweak

theorem supportedUpper (w iw : Nat → Nat → Int) (f p : Nat → Int) (e : Array Int)
    (S : Int) (hv : sites.all (checkVertex f p e) = true)
    (hw : ∀ i ∈ sites, ∀ d ∈ dirs, high true i = false ∨ high true (advance i d) = false →
       w i d ≤ S*upperWeight i (advance i d)) :
    sumBy (graphEdges w iw f e) (primal p) ≤ S*sumBy sites (primalRow p e) := by
  rw [sumEdges, sumBy_comm dirs sites, ← sumBy_scale]
  apply sumBy_mono
  intro i hi
  change sumBy dirs _ ≤ S*sumBy dirs _
  rw [← sumBy_scale]
  apply sumBy_mono
  intro d hd
  change w i d*(Q*e[d]! + FiniteConductance.grad p ⟨i,advance i d,Q*e[d]!,q f i d,w i d,iw i d⟩)*
      (Q*e[d]! + FiniteConductance.grad p ⟨i,advance i d,Q*e[d]!,q f i d,w i d,iw i d⟩) ≤
    S*(upperWeight i (advance i d)*SixDistance.grad p e i d*SixDistance.grad p e i d)
  have hdrop : Q*e[d]! + FiniteConductance.grad p ⟨i,advance i d,Q*e[d]!,q f i d,w i d,iw i d⟩ =
      SixDistance.grad p e i d := by simp [FiniteConductance.grad, SixDistance.grad]; omega
  rw [hdrop]
  have hb := List.all_eq_true.mp hv i hi
  simp only [checkVertex, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, Bool.or_eq_true,
    Bool.not_eq_true'] at hb
  have hu := (hb.2 d hd).2
  by_cases hh : high true i = true ∧ high true (advance i d) = true
  · have hz : SixDistance.grad p e i d = 0 := by
      rcases hu with hu | hu
      · simp [hh.1,hh.2] at hu
      · exact hu
    simp [hz]
  · have hh' : high true i = false ∨ high true (advance i d) = false := by
      cases ha : high true i <;> cases hb : high true (advance i d) <;> simp_all
    have hnon (x : Int) : 0 ≤ x*x := by
      by_cases hx : 0 ≤ x
      · exact Int.mul_nonneg hx hx
      · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)
    have h := Int.mul_le_mul_of_nonneg_right (hw i hi d hd hh')
      (hnon (SixDistance.grad p e i d))
    simpa [Int.mul_assoc] using h

#print axioms supportedLower
#print axioms supportedUpper
end SixDistance
