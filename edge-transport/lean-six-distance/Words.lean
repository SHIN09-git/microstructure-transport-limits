import Joint
set_option linter.unusedSimpArgs false
namespace SixDistance
def sumOn {α : Type} (xs : List α) (f : α → Int) : Int := (xs.map f).sum

theorem sum_add {α : Type} (xs : List α) (f g : α → Int) :
    sumOn xs (fun x => f x + g x) = sumOn xs f + sumOn xs g := by
  induction xs with
  | nil => rfl
  | cons a xs ih =>
    simp only [sumOn, List.map_cons, List.sum_cons] at *
    rw [ih]
    omega

theorem sum_mul {α : Type} (xs : List α) (f : α → Int) (n : Int) :
    sumOn xs (fun x => n * f x) = n * sumOn xs f := by
  induction xs with
  | nil => simp [sumOn]
  | cons a xs ih =>
    simp only [sumOn, List.map_cons, List.sum_cons] at *
    rw [ih, Int.mul_add]

theorem sum_swap {α β : Type} (xs : List α) (ys : List β) (f : α → β → Int) :
    sumOn xs (fun x => sumOn ys (f x)) = sumOn ys (fun y => sumOn xs (fun x => f x y)) := by
  induction xs with
  | nil =>
    have hz : sumOn ys (fun _ => 0) = 0 := by
      simpa using sum_mul ys (fun _ => 0) 0
    simpa [sumOn] using hz.symm
  | cons a xs ih =>
    calc
      _ = sumOn ys (f a) + sumOn xs (fun x => sumOn ys (f x)) := rfl
      _ = sumOn ys (f a) + sumOn ys (fun y => sumOn xs (fun x => f x y)) := by rw [ih]
      _ = _ := (sum_add ys (f a) (fun y => sumOn xs (fun x => f x y))).symm

def subwords {α : Type} : List α → List (List α)
  | [] => [[]]
  | a::ds => subwords ds ++ (subwords ds).map (a::·)

theorem subwords_length {α : Type} (ds l : List α) (hl : l ∈ subwords ds) :
    l.length ≤ ds.length := by
  induction ds generalizing l with
  | nil => simpa [subwords] using hl
  | cons a ds ih =>
    simp only [subwords, List.mem_append, List.mem_map] at hl
    rcases hl with hp | ⟨z,hz,rfl⟩
    · have := ih l hp; simp; omega
    · have := ih z hz; simp; omega

theorem sum_append' {α : Type} (xs ys : List α) (f : α → Int) :
    sumOn (xs ++ ys) f = sumOn xs f + sumOn ys f := by
  induction xs with
  | nil => simp [sumOn]
  | cons a xs ih =>
    simp only [List.cons_append, sumOn, List.map_cons, List.sum_cons] at *
    rw [ih]; omega

theorem expand {α : Type} (ds : List α) (f : α → Int) :
    prod (ds.map (fun a => 1+f a)) = sumOn (subwords ds) (fun l => prod (l.map f)) := by
  induction ds with
  | nil => rfl
  | cons a ds ih =>
    simp only [List.map_cons, prod, subwords, sum_append']
    have he : sumOn (List.map (a :: ·) (subwords ds)) (fun l => prod (List.map f l)) =
        f a * sumOn (subwords ds) (fun l => prod (List.map f l)) := by
      simpa only [sumOn, List.map_map, Function.comp_def, List.map_cons, prod] using
        sum_mul (subwords ds) (fun l => prod (l.map f)) (f a)
    rw [ih,he,Int.add_mul,Int.one_mul]

theorem prod_mul {α : Type} (xs : List α) (f g : α → Int) :
    prod (xs.map (fun x => f x * g x)) = prod (xs.map f) * prod (xs.map g) := by
  induction xs with
  | nil => simp [prod]
  | cons x xs ih =>
    simp only [List.map_cons, prod, ih]
    simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm]

theorem prod_neg {α : Type} (xs : List α) (f : α → Int) :
    prod (xs.map (fun x => -f x)) = (-1)^xs.length * prod (xs.map f) := by
  induction xs with
  | nil => simp [prod]
  | cons x xs ih =>
    simp only [List.map_cons, prod, ih, List.length_cons, Int.pow_succ]
    simp [Int.mul_assoc, Int.mul_left_comm, Int.mul_comm, Int.neg_mul, Int.mul_neg]

abbrev Slot := Site × Bool
def measured (y u : Site) (a : Slot) : Int :=
  sign a.2 * sign (plus (add (add y u) a.1))
def term (l : List Slot) (y u : Site) : Int := prod (l.map (measured y u))

theorem term_cancel (l : List Slot) (y : Site)
    (h : l.length ∈ ([1,3,5] : List Nat)) : sumOn cosetPoints (term l y) = 0 := by
  have hn : (l.map Prod.fst).length ∈ ([1,3,5] : List Nat) := by simpa using h
  have hz := concrete_odd_coset (l.map Prod.fst) y hn
  have he : ∀ u, term l y u = prod (l.map (fun a => sign a.2)) * productAt (l.map Prod.fst) y u := by
    intro u
    unfold term measured
    rw [prod_mul]
    simp [productAt, List.map_map, Function.comp_def]
  have hz' : sumOn cosetPoints (productAt (l.map Prod.fst) y) = 0 := hz
  unfold sumOn
  rw [List.map_congr_left (fun u _ => he u)]
  change sumOn cosetPoints (fun u => _ * productAt (l.map Prod.fst) y u) = 0
  rw [sum_mul, hz', Int.mul_zero]

theorem monomial_equal (l : List Slot) (y : Site) (h : l.length ≤ 6) :
    sumOn cosetPoints (term l y) =
      sumOn cosetPoints (fun u => prod (l.map (fun a => -measured y u a))) := by
  have hprod : ∀ u, prod (l.map (fun a => -measured y u a)) =
      (-1)^l.length * term l y u := fun u => prod_neg l (measured y u)
  simp only [hprod, sum_mul]
  have hh : l.length = 0 ∨ l.length = 1 ∨ l.length = 2 ∨ l.length = 3 ∨
        l.length = 4 ∨ l.length = 5 ∨ l.length = 6 := by omega
  rcases hh with hk|hk|hk|hk|hk|hk|hk
  all_goals rw [hk]
  all_goals first
    | rw [term_cancel l y (by rw [hk]; decide)]; simp
    | simp

def matchCount (complement : Bool) (ds : List Slot) (y : Site) : Int :=
  sumOn cosetPoints (fun u =>
    if ds.all (fun a => (plus (add (add y u) a.1) != complement) == a.2) then 1 else 0)

theorem weighted_word (b : Bool) (ds : List Slot) (y u : Site) :
    prod (ds.map (fun a => 1 + (if b then -measured y u a else measured y u a))) =
      2^ds.length * (if ds.all
        (fun a => (plus (add (add y u) a.1) != b) == a.2) then 1 else 0) := by
  induction ds with
  | nil => simp [prod]
  | cons a ds ih =>
    simp only [List.map_cons, prod, List.all_cons, List.length_cons, Int.pow_succ]
    rw [ih]
    rcases a with ⟨d,w⟩
    unfold measured
    by_cases hp : plus (add (add y u) d) = true
    · cases b <;> cases w <;>
        simp [sign, hp, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] <;> rw [hp] <;> rfl
    · have hq := Bool.eq_false_iff.mpr hp
      cases b <;> cases w <;>
        simp [sign, hq, Int.mul_assoc, Int.mul_left_comm, Int.mul_comm] <;> rw [hq] <;> rfl


theorem same_word_on_coset (ds : List Slot) (y : Site) (h : ds.length ≤ 6) :
    matchCount false ds y = matchCount true ds y := by
  have hne : (2 : Int)^ds.length ≠ 0 := by
    have hp : 0 < (2 : Int)^ds.length := Int.pow_pos (by decide)
    omega
  apply Int.eq_of_mul_eq_mul_left hne
  unfold matchCount
  rw [← sum_mul, ← sum_mul]
  simp only [← weighted_word, Bool.false_eq_true, Bool.true_eq, if_true, if_false]
  simp only [expand]
  simp only [sum_swap cosetPoints (subwords ds)]
  apply congrArg List.sum
  apply List.map_congr_left
  intro l hl
  exact monomial_equal l y (Nat.le_trans (subwords_length ds l hl) h)


def residues : List Site :=
  (List.range 27).map (fun i => (i%3,(i/3)%3,i/9))

def totalWordCount (b : Bool) (ds : List Slot) : Int :=
  sumOn residues (matchCount b ds)

theorem exact_word_counts_through_six (ds : List Slot) (h : ds.length ≤ 6) :
    totalWordCount false ds = totalWordCount true ds := by
  unfold totalWordCount sumOn
  apply congrArg List.sum
  apply List.map_congr_left
  intro y _
  exact same_word_on_coset ds y h

#print axioms exact_word_counts_through_six
#print axioms same_word_on_coset
end SixDistance
