import Core
import Shift
import Algebra
namespace SixDistance
def sign (b : Bool) : Int := if b then 1 else -1
theorem sign_flip (a b : Bool) : sign (a != b) = (if b then -sign a else sign a) := by
  cases a <;> cases b <;> decide

theorem add_assoc (a b c : Site) : add a (add b c) = add (add a b) c := by
  rcases a with ⟨a1,a2,a3⟩
  rcases b with ⟨x,y,z⟩
  rcases c with ⟨u,v,w⟩
  simp [add, Prod.mk.injEq] <;> omega

theorem coset_multiple (u : Site) (h : u ∈ cosetPoints) :
    u.1 % 3 = 0 ∧ u.2.1 % 3 = 0 ∧ u.2.2 % 3 = 0 := by
  unfold cosetPoints at h
  obtain ⟨k, _, rfl⟩ := List.mem_map.mp h
  simp

def picks (ds : List Site) (y : Site) (r : Nat) : List (Bool × Int) :=
  ds.map (fun d => (role (add y d) == r, 0))

def oddAt (ds : List Site) (y : Site) (r : Nat) : Bool :=
  selectedOdd (picks ds y r)

def row (ds : List Site) (y u : Site) (r : Nat) : List (Bool × Int) :=
  ds.map (fun d => (role (add y d) == r, sign (plus (add (add y u) d))))

theorem sameOdd (ds : List Site) (y u : Site) (r : Nat) :
    selectedOdd (row ds y u r) = oddAt ds y r := by
  induction ds with
  | nil => rfl
  | cons d ds ih => simp [row, oddAt, picks, selectedOdd] at *; rw [ih]

theorem choose6 (i : Nat) (hi : i<3) :
    (cosetPoints.map (fun x => add x (shift i 6))).Perm cosetPoints := by
  have h : i=0 ∨ i=1 ∨ i=2 := by omega
  rcases h with rfl|rfl|rfl
  · exact translate_0_6
  · exact translate_1_6
  · exact translate_2_6

theorem choose3 (i : Nat) (hi : i<3) :
    (cosetPoints.map (fun x => add x (shift i 3))).Perm cosetPoints := by
  have h : i=0 ∨ i=1 ∨ i=2 := by omega
  rcases h with rfl|rfl|rfl
  · exact translate_0_3
  · exact translate_1_3
  · exact translate_2_3

def productAt (ds : List Site) (y u : Site) : Int :=
  prod (ds.map (fun d => sign (plus (add (add y u) d))))

theorem row_product (ds : List Site) (y u : Site) (r : Nat) :
    prod ((row ds y u r).map Prod.snd) = productAt ds y u := by
  simp [row, productAt, List.map_map, Function.comp_def]

theorem concrete_cancel (ds : List Site) (y : Site) (i : Nat) (hi : i<3)
    (eligible : oddAt ds y i = true ∨
      (oddAt ds y 3 = true ∧ ∀ d ∈ ds, role (add y d) ≠ i)) :
    (cosetPoints.map (productAt ds y)).sum = 0 := by
  rcases eligible with h6 | ⟨h3, absent⟩
  · apply coset_cancel _ _ (choose6 i hi)
    intro u hu
    obtain ⟨ha,hb,hc⟩ := coset_multiple u hu
    have hm : ds.map (fun d => sign (plus (add (add y (add u (shift i 6))) d))) =
        flipFactors (row ds y u i) := by
      simp only [flipFactors, row, List.map_map, Function.comp_def]
      apply List.map_congr_left
      intro d hd
      have hs : plus (add (add (add y u) (shift i 6)) d) =
          (plus (add (add y u) d) != (role (add (add y u) d) == i)) :=
        Shift.offset_flip6 i (add y u) d hi
      have hr : role (add (add y u) d) = role (add y d) :=
        Shift.role_coset y u d ha hb hc
      rw [add_assoc, hs, hr, sign_flip]
    unfold productAt
    rw [hm, flip_product, sameOdd, h6]
    simp [row_product, productAt]
  · apply coset_cancel _ _ (choose3 i hi)
    intro u hu
    obtain ⟨ha,hb,hc⟩ := coset_multiple u hu
    have hm : ds.map (fun d => sign (plus (add (add y (add u (shift i 3))) d))) =
        flipFactors (row ds y u 3) := by
      simp only [flipFactors, row, List.map_map, Function.comp_def]
      apply List.map_congr_left
      intro d hd
      have hn : role (add (add y u) d) ≠ i := by
        have hr : role (add (add y u) d) = role (add y d) := Shift.role_coset y u d ha hb hc
        rw [hr]
        exact absent d hd
      have hs : plus (add (add (add y u) (shift i 3)) d) =
          (plus (add (add y u) d) != (role (add (add y u) d) == 3)) :=
        Shift.offset_flip3 i (add y u) d hi hn
      have hr : role (add (add y u) d) = role (add y d) :=
        Shift.role_coset y u d ha hb hc
      rw [add_assoc, hs, hr, sign_flip]
    unfold productAt
    rw [hm, flip_product, sameOdd, h3]
    simp [row_product, productAt]


def roleSeq (ds : List Site) (y : Site) : List Nat :=
  ds.map (fun d => role (add y d))

theorem parity_next (n : Nat) : (!(n%2 == 1)) = ((n+1)%2 == 1) := by
  rw [Bool.eq_iff_iff]
  simp
  omega

theorem oddAt_count (ds : List Site) (y : Site) (r : Nat) :
    oddAt ds y r = (tall r (roleSeq ds y) % 2 == 1) := by
  induction ds with
  | nil => rfl
  | cons d ds ih =>
    cases hh : role (add y d) == r <;>
      simp [oddAt, picks, selectedOdd, tall, roleSeq, hh] at *
    · exact ih
    · rw [ih]
      have hh2 := congrArg Bool.not (parity_next ((List.filter (fun x => x == r) (List.map (fun d => role (add y d)) ds)).length))
      simpa using hh2

theorem roleSeq_member (ds : List Site) (y : Site) :
    roleSeq ds y ∈ roles ds.length := by
  induction ds with
  | nil => simp [roleSeq, roles]
  | cons d ds ih =>
    unfold roleSeq at *
    simp only [List.map_cons, List.length_cons, roles]
    apply List.mem_flatMap.mpr
    refine ⟨_, ih, List.mem_map.mpr ⟨role (add y d), ?_, rfl⟩⟩
    apply List.mem_range.mpr
    rcases (add y d) with ⟨a,b,c⟩
    exact Shift.bounded_role a b c

theorem concrete_odd_coset (ds : List Site) (y : Site)
    (h : ds.length ∈ ([1,3,5] : List Nat)) :
    (cosetPoints.map (productAt ds y)).sum = 0 := by
  have hcov := (List.all_eq_true.mp cancel_odd_roles) ds.length h
  have hc := (List.all_eq_true.mp hcov) (roleSeq ds y) (roleSeq_member ds y)
  unfold cancellable at hc
  obtain ⟨i,hi,hc⟩ := List.any_eq_true.mp hc
  apply concrete_cancel ds y i (List.mem_range.mp hi)
  rw [Bool.or_eq_true] at hc
  rcases hc with hp | hp
  · exact Or.inl (by rwa [oddAt_count])
  · rw [Bool.and_eq_true] at hp
    have h0 : tall i (roleSeq ds y) = 0 := by simpa using hp.1
    refine Or.inr ⟨by rw [oddAt_count]; exact hp.2, ?_⟩
    intro d hd he
    have hm : role (add y d) ∈ roleSeq ds y := List.mem_map.mpr ⟨d,hd,rfl⟩
    have hf : role (add y d) ∈ (roleSeq ds y).filter (· == i) :=
      List.mem_filter.mpr ⟨hm, by simp [he]⟩
    have hpos := List.length_pos_of_mem hf
    change 0 < tall i (roleSeq ds y) at hpos
    omega

#print axioms concrete_odd_coset
#print axioms concrete_cancel
end SixDistance
