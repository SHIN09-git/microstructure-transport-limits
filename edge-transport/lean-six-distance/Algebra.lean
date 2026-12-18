import Std
namespace SixDistance

-- A translated product sum cancels when the translation negates its
-- values. This statement needs only the permutation of the value list.
theorem neg_sum_zero (xs : List Int)
    (h : (xs.map (fun x => -x)).sum = xs.sum) : xs.sum = 0 := by
  have aux (ys : List Int) : (ys.map (fun x => -x)).sum = -ys.sum := by
    induction ys with
    | nil => simp
    | cons y ys ih =>
      simp only [List.map_cons, List.sum_cons, ih]
      omega
  rw [aux] at h
  omega

def parityParts : List Int → Int × Int
  | [] => (1,0)
  | x :: xs =>
    let (e,o) := parityParts xs
    (e+x*o,o+x*e)

def prod : List Int → Int
  | [] => 1
  | x :: xs => x * prod xs

theorem word_parity (xs : List Int) :
    prod (xs.map (fun a => 1+a)) = (parityParts xs).1+(parityParts xs).2 ∧
    prod (xs.map (fun a => 1-a)) = (parityParts xs).1-(parityParts xs).2 := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    rcases ih with ⟨hp,hm⟩
    simp only [List.map_cons, prod, hp, hm, parityParts]
    simp only [Int.add_mul, Int.sub_mul, Int.mul_add, Int.mul_sub, Int.one_mul]
    omega

def selectedOdd : List (Bool × Int) → Bool
  | [] => false
  | (b,_) :: xs => b != selectedOdd xs

def flipFactors (xs : List (Bool × Int)) : List Int :=
  xs.map (fun (b,x) => if b then -x else x)

theorem flip_product (xs : List (Bool × Int)) :
    prod (flipFactors xs) =
      if selectedOdd xs then -prod (xs.map Prod.snd) else prod (xs.map Prod.snd) := by
  induction xs with
  | nil => decide
  | cons x xs ih =>
    rcases x with ⟨b,v⟩
    unfold flipFactors at *
    cases b <;> cases hx : selectedOdd xs <;>
      simp [selectedOdd, hx, prod, ih, Int.neg_mul, Int.mul_neg]

theorem cancel_from_odd_pairing (xs : List (List (Bool × Int)))
    (odd : ∀ row ∈ xs, selectedOdd row = true)
    (sameSum : (xs.map (fun row => prod (flipFactors row))).sum =
      (xs.map (fun row => prod (row.map Prod.snd))).sum) :
    (xs.map (fun row => prod (row.map Prod.snd))).sum = 0 := by
  apply neg_sum_zero
  have aux : ∀ rows : List (List (Bool × Int)),
      (∀ row ∈ rows, selectedOdd row = true) →
      rows.map (fun row => prod (flipFactors row)) =
        (rows.map (fun row => prod (row.map Prod.snd))).map (fun x => -x) := by
    intro rows
    induction rows with
    | nil => intro h; rfl
    | cons row rows ih =>
      intro h
      have hr := h row (by simp)
      have ht : ∀ r ∈ rows, selectedOdd r = true := by
        intro r hm
        exact h r (by simp [hm])
      simp only [List.map_cons]
      rw [ih ht, flip_product, hr]
      rfl
  rw [← aux xs odd]
  exact sameSum

#print axioms flip_product
#print axioms cancel_from_odd_pairing
#print axioms neg_sum_zero
#print axioms word_parity
end SixDistance
