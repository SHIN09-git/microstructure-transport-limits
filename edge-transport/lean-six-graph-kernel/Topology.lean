import Basic
import GraphDuality

namespace SixDistance
open FiniteConductance

theorem dirs_cases {d : Nat} (h : d ∈ dirs) : d = 0 ∨ d = 1 ∨ d = 2 := by
  simpa [dirs] using h

theorem advance_bound {i d : Nat} (hd : d ∈ dirs) : advance i d < 1728 := by
  rcases dirs_cases hd with h | h | h <;> subst d <;>
    simp [advance, index, site, shift, add] <;> omega

theorem retreat_bound {i d : Nat} (hd : d ∈ dirs) : retreat i d < 1728 := by
  rcases dirs_cases hd with h | h | h <;> subst d <;>
    simp [retreat, index, site, shift, add] <;> omega

theorem retreat_advance {i d : Nat} (hi : i < 1728) (hd : d ∈ dirs) :
    retreat (advance i d) d = i := by
  rcases dirs_cases hd with h | h | h <;> subst d <;>
    simp [retreat, advance, index, site, shift, add] <;> omega

theorem advance_retreat {i d : Nat} (hi : i < 1728) (hd : d ∈ dirs) :
    advance (retreat i d) d = i := by
  rcases dirs_cases hd with h | h | h <;> subst d <;>
    simp [retreat, advance, index, site, shift, add] <;> omega

def graphEdges (w iw : Nat → Nat → Int) (f : Nat → Int) (e : Array Int) : List Edge :=
  dirs.flatMap (fun d => sites.map (fun i =>
    ⟨i, advance i d, Q*e[d]!, q f i d, w i d, iw i d⟩))

theorem sumEdges (w iw : Nat → Nat → Int) (f : Nat → Int) (e : Array Int) (F : Edge → Int) :
    sumBy (graphEdges w iw f e) F =
    sumBy dirs (fun d => sumBy sites (fun i =>
      F ⟨i, advance i d, Q*e[d]!, q f i d, w i d, iw i d⟩)) := by
  unfold graphEdges
  have h (xs ys : List Int) : (xs++ys).sum = xs.sum+ys.sum := by
    induction xs with
    | nil => simp
    | cons x xs ih => simp only [List.cons_append, List.sum_cons, ih]; omega
  simp only [dirs, List.flatMap_cons, List.flatMap_nil, List.append_nil, sumBy,
    List.map_append, List.map_map, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
    Int.add_zero, h, Function.comp_def]

theorem divRow (w iw : Nat → Nat → Int) (f : Nat → Int) (e : Array Int)
    {v : Nat} (hv : v ∈ sites) :
    div (graphEdges w iw f e) v =
    (dirs.map (fun d => q f (retreat v d) d - q f v d)).sum := by
  have hv' : v < 1728 := by simpa [sites] using hv
  have hn : sites.Nodup := List.nodup_range
  unfold div
  rw [sumEdges]
  apply congrArg List.sum
  apply List.map_congr_left
  intro d hd
  change sumBy sites (fun i =>
    (if v = advance i d then q f i d else 0) - (if v = i then q f i d else 0)) = _
  rw [sumBy_sub]
  have hr : retreat v d ∈ sites := by simpa [sites] using (retreat_bound (i := v) hd)
  have heq (i : Nat) (hi : i ∈ sites) : v = advance i d ↔ i = retreat v d := by
    constructor
    · intro he
      rw [he, retreat_advance (by simpa [sites] using hi) hd]
    · intro he
      rw [he, advance_retreat hv' hd]
  have hin : sumBy sites (fun i => if v = advance i d then q f i d else 0) =
      q f (retreat v d) d := by
    calc
      _ = sumBy sites (fun i => if i = retreat v d then q f i d else 0) := by
        apply congrArg List.sum
        apply List.map_congr_left
        intro i hi
        simp only [heq i hi]
      _ = _ := by rw [sumBy_oneHot _ _ _ hn, if_pos hr]
  rw [hin]
  rw [show (fun i => if v = i then q f i d else 0) = (fun i => if i = v then q f i d else 0) by
    funext i
    simp only [eq_comm (a := v) (b := i)]]
  rw [sumBy_oneHot _ _ _ hn, if_pos hv]

#print axioms divRow
end SixDistance
