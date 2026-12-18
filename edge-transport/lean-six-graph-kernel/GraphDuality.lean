import Std

namespace FiniteConductance

structure Edge where
  tail : Nat
  head : Nat
  load : Int
  flux : Int
  weight : Int
  inverseWeight : Int

def sumBy {α : Type} (xs : List α) (f : α → Int) : Int := (xs.map f).sum

theorem sumBy_add {α : Type} (xs : List α) (f g : α → Int) :
    sumBy xs (fun x => f x + g x) = sumBy xs f + sumBy xs g := by
  induction xs with
  | nil => simp [sumBy]
  | cons x xs ih =>
    simp only [sumBy, List.map_cons, List.sum_cons] at ih ⊢
    omega

theorem sumBy_sub {α : Type} (xs : List α) (f g : α → Int) :
    sumBy xs (fun x => f x - g x) = sumBy xs f - sumBy xs g := by
  induction xs with
  | nil => simp [sumBy]
  | cons x xs ih =>
    simp only [sumBy, List.map_cons, List.sum_cons] at ih ⊢
    omega

theorem sumBy_mono {α : Type} (xs : List α) (f g : α → Int)
    (h : ∀ x ∈ xs, f x ≤ g x) : sumBy xs f ≤ sumBy xs g := by
  induction xs with
  | nil => simp [sumBy]
  | cons x xs ih =>
    have h₁ := h x (by simp)
    have h₂ := ih (fun a ha => h a (by simp [ha]))
    simp only [sumBy, List.map_cons, List.sum_cons] at h₂ ⊢
    omega

theorem sumBy_zero {α : Type} (xs : List α) : sumBy xs (fun _ => 0) = 0 := by
  induction xs with
  | nil => rfl
  | cons x xs ih =>
    change 0 + sumBy xs (fun _ => 0) = 0
    omega

theorem sumBy_comm {α β : Type} (xs : List α) (ys : List β) (f : α → β → Int) :
    sumBy xs (fun x => sumBy ys (f x)) = sumBy ys (fun y => sumBy xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    change 0 = sumBy ys (fun _ => 0)
    exact (sumBy_zero ys).symm
  | cons x xs ih =>
    change sumBy ys (f x) + sumBy xs (fun z => sumBy ys (f z)) =
      sumBy ys (fun y => f x y + sumBy xs (fun z => f z y))
    rw [sumBy_add, ih]

theorem sumBy_scale {α : Type} (xs : List α) (f : α → Int) (c : Int) :
    sumBy xs (fun x => c * f x) = c * sumBy xs f := by
  induction xs with
  | nil => simp [sumBy]
  | cons x xs ih =>
    simp only [sumBy, List.map_cons, List.sum_cons] at ih ⊢
    rw [Int.mul_add, ih]

theorem sumBy_oneHot (xs : List Nat) (u : Nat) (f : Nat → Int)
    (hn : xs.Nodup) :
    sumBy xs (fun v => if v = u then f v else 0) = if u ∈ xs then f u else 0 := by
  induction xs with
  | nil => simp [sumBy]
  | cons x xs ih =>
    have h := List.nodup_cons.mp hn
    change (if x = u then f x else 0) + sumBy xs (fun v => if v = u then f v else 0) =
      if u ∈ x :: xs then f u else 0
    rw [ih h.2]
    by_cases e : x = u
    · subst u
      simp [h.1]
    · simp [e, Ne.symm e]

def incoming (e : Edge) (v : Nat) : Int := if v = e.head then e.flux else 0
def outgoing (e : Edge) (v : Nat) : Int := if v = e.tail then e.flux else 0
def div (es : List Edge) (v : Nat) : Int :=
    sumBy es (fun e => incoming e v - outgoing e v)
def grad (pot : Nat → Int) (e : Edge) : Int := pot e.head - pot e.tail

theorem edgeParts (vs : List Nat) (hn : vs.Nodup) (p : Nat → Int) (e : Edge)
    (hh : e.head ∈ vs) (ht : e.tail ∈ vs) :
    sumBy vs (fun v => (incoming e v - outgoing e v) * p v) = e.flux * grad p e := by
  have h₁ : sumBy vs (fun v => incoming e v * p v) = e.flux * p e.head := by
    calc
      _ = sumBy vs (fun v => if v = e.head then e.flux * p v else 0) := by
        apply congrArg List.sum
        apply List.map_congr_left
        intro v _
        by_cases h : v = e.head <;> simp [incoming, h]
      _ = _ := (sumBy_oneHot vs e.head (fun v => e.flux * p v) hn).trans (if_pos hh)
  have h₂ : sumBy vs (fun v => outgoing e v * p v) = e.flux * p e.tail := by
    calc
      _ = sumBy vs (fun v => if v = e.tail then e.flux * p v else 0) := by
        apply congrArg List.sum
        apply List.map_congr_left
        intro v _
        by_cases h : v = e.tail <;> simp [outgoing, h]
      _ = _ := (sumBy_oneHot vs e.tail (fun v => e.flux * p v) hn).trans (if_pos ht)
  simp only [Int.sub_mul, sumBy_sub, h₁, h₂, grad, Int.mul_sub]

theorem periodicCancellation (vs : List Nat) (es : List Edge) (p : Nat → Int)
    (hn : vs.Nodup)
    (hv : ∀ e ∈ es, e.tail ∈ vs ∧ e.head ∈ vs)
    (hz : ∀ v ∈ vs, div es v = 0) :
    sumBy es (fun e => e.flux * grad p e) = 0 := by
  calc
    _ = sumBy es (fun e => sumBy vs (fun v => (incoming e v - outgoing e v) * p v)) := by
      apply congrArg List.sum
      apply List.map_congr_left
      intro e he
      exact (edgeParts vs hn p e (hv e he).2 (hv e he).1).symm
    _ = sumBy vs (fun v => sumBy es (fun e => (incoming e v - outgoing e v) * p v)) :=
      sumBy_comm es vs _
    _ = sumBy vs (fun v => div es v * p v) := by
      apply congrArg List.sum
      apply List.map_congr_left
      intro v _
      simp only [Int.mul_comm _ (p v), sumBy_scale, div]
    _ = 0 := by
      have heq : vs.map (fun v => div es v * p v) = vs.map (fun _ => (0 : Int)) := by
        apply List.map_congr_left
        intro v hm
        simp [hz v hm]
      unfold sumBy
      rw [heq]
      exact sumBy_zero vs

private theorem sq (x : Int) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact Int.mul_nonneg h h
  · have hn : x ≤ 0 := by omega
    exact Int.mul_nonneg_of_nonpos_of_nonpos hn hn

-- a/D and b/D encode conductivity and its reciprocal, respectively.
theorem edgeWeakDuality (D a b q x : Int) (hD : 0 < D) (ha : 0 < a)
    (hab : a*b = D*D) :
    2*D*q*x-b*q*q ≤ a*x*x := by
  have he : a * (a*x*x-(2*D*q*x-b*q*q)) = (a*x-D*q)*(a*x-D*q) := by grind
  have hnon := sq (a*x-D*q)
  have hp : a * 0 ≤ a * (a*x*x-(2*D*q*x-b*q*q)) := by simpa [he] using hnon
  have hd := Int.le_of_mul_le_mul_left hp ha
  omega

def primal (p : Nat → Int) (e : Edge) : Int :=
  e.weight*(e.load+grad p e)*(e.load+grad p e)

def dual (D : Int) (e : Edge) : Int :=
  2*D*e.flux*e.load-e.inverseWeight*e.flux*e.flux

theorem weakDuality (vs : List Nat) (es : List Edge) (p : Nat → Int) (D : Int)
    (hD : 0 < D) (hn : vs.Nodup)
    (hv : ∀ e ∈ es, e.tail ∈ vs ∧ e.head ∈ vs)
    (hz : ∀ v ∈ vs, div es v = 0)
    (hc : ∀ e ∈ es, 0 < e.weight ∧ e.weight*e.inverseWeight = D*D) :
    sumBy es (dual D) ≤ sumBy es (primal p) := by
  have hi := sumBy_mono es
    (fun e => dual D e + 2*D*(e.flux*grad p e)) (primal p) (by
      intro e he
      have h := edgeWeakDuality D e.weight e.inverseWeight e.flux
        (e.load + grad p e) hD (hc e he).1 (hc e he).2
      have heq : dual D e + 2*D*(e.flux*grad p e) =
          2*D*e.flux*(e.load + grad p e) - e.inverseWeight*e.flux*e.flux := by
        unfold dual
        grind
      simpa [heq, primal] using h)
  rw [sumBy_add, sumBy_scale, periodicCancellation vs es p hn hv hz] at hi
  simpa using hi

-- Three-site ring with unequal rational conductances 1, 2, 3,
-- and Q=11: each oriented unit edge has the same affine drop Q.
def ringVs : List Nat := [0,1,2]
def ringEs : List Edge :=
  [⟨0,1,11,18,6,6⟩, ⟨1,2,11,18,12,3⟩, ⟨2,0,11,18,18,2⟩]
def ringPot (v : Nat) : Int := if v = 1 then 7 else if v = 2 then 5 else 0

private theorem ringCover : ∀ e ∈ ringEs, e.tail ∈ ringVs ∧ e.head ∈ ringVs := by
  intro e h
  simp only [ringEs, List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with h | h | h <;> subst e <;> decide

private theorem ringDiv : ∀ v ∈ ringVs, div ringEs v = 0 := by
  intro v h
  simp only [ringVs, List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with h | h | h <;> subst v <;> decide

private theorem ringWeights : ∀ e ∈ ringEs, 0 < e.weight ∧ e.weight*e.inverseWeight = 6*6 := by
  intro e h
  simp only [ringEs, List.mem_cons, List.not_mem_nil, or_false] at h
  rcases h with h | h | h <;> subst e <;> decide

theorem ringPrimalWitness : sumBy ringEs (primal ringPot) = 3564 := by decide
theorem ringDualWitness : sumBy ringEs (dual 6) = 3564 := by decide

theorem ringOptimal (p : Nat → Int) : 3564 ≤ sumBy ringEs (primal p) := by
  have h := weakDuality ringVs ringEs p 6 (by decide) (by decide) ringCover ringDiv ringWeights
  rw [ringDualWitness] at h
  exact h

#print axioms ringPrimalWitness
#print axioms ringDualWitness
#print axioms ringOptimal
#print axioms periodicCancellation
#print axioms edgeWeakDuality
#print axioms weakDuality

end FiniteConductance
