import Std

namespace SixDistance
set_option maxRecDepth 10000
set_option maxHeartbeats 20000000

abbrev Site := Nat × Nat × Nat
def add (a b : Site) : Site :=
  ((a.1+b.1)%12, (a.2.1+b.2.1)%12, (a.2.2+b.2.2)%12)
def addr (x : Site) : Nat := x.1%3 + 3*(x.2.1%3) + 9*(x.2.2%3)
def role (x : Site) : Nat :=
  (( "300111111200232200200212213".toList[addr x]!).toNat - '0'.toNat)
def sq (u : Nat) : Bool := u%4 < 2
def mode (r : Nat) (x : Site) : Bool :=
  if r == 0 then sq (x.1/3)
  else if r == 1 then sq (x.2.1/3)
  else if r == 2 then sq (x.2.2/3)
  else ((x.1/3+x.2.1/3+x.2.2/3)%2 == 0)
def plus (x : Site) : Bool :=
  ("--+--+++---+-++++-++-++----".toList[addr x]! == '+') == mode (role x) x
def hiWord (complement : Bool) (s : List Site) (x : Site) : Bool :=
  s.all (fun d => plus (add x d) != complement)
def witness : List Site :=
  [(0,0,0),(6,8,2),(11,2,8),(11,6,6),(3,9,5),(3,2,6),(11,10,1)]
def countSlice (g : Site → Bool) (i : Nat) : Nat :=
  ((List.range 144).filter (fun j => g (i,j/12,j%12))).length
def counts (g : Site → Bool) : List Nat := (List.range 12).map (countSlice g)
def balance : Prop := (counts plus).sum = 864 ∧
    (counts (fun x => !plus x)).sum = 864

-- Fixed role lists, not all spatial offset tuples. A +6 shift on
-- coordinate i flips precisely role i; +3 flips role 3 whenever role i is absent.
def tall (i : Nat) (rs : List Nat) : Nat := (rs.filter (· == i)).length
def cancellable (rs : List Nat) : Bool :=
  (List.range 3).any (fun i => tall i rs % 2 == 1 ||
    (tall i rs == 0 && tall 3 rs % 2 == 1))
def roles : Nat → List (List Nat)
  | 0 => [[]]
  | k+1 => (roles k).flatMap (fun rs => (List.range 4).map (· :: rs))
theorem cancel_odd_roles :
    ([1,3,5] : List Nat).all (fun k => (roles k).all cancellable) = true := by
  decide

def shift (i n : Nat) : Site :=
  if i == 0 then (n,0,0) else if i == 1 then (0,n,0) else (0,0,n)
def cosetPoints : List Site :=
  (List.range 64).map (fun i => (3*(i/16),3*((i/4)%4),3*(i%4)))
theorem local_shift_signs :
    (List.range 3).all (fun i =>
      (List.range 4).all (fun r => cosetPoints.all (fun x =>
        (mode r (add x (shift i 6)) == (mode r x != (r == i))) &&
        (r == i || (mode r (add x (shift i 3)) == (mode r x != (r == 3))))))) = true := by
  decide

theorem translate_0_3 :
    (cosetPoints.map (fun x => add x (shift 0 3))).Perm cosetPoints := by decide

theorem translate_0_6 :
    (cosetPoints.map (fun x => add x (shift 0 6))).Perm cosetPoints := by decide

theorem translate_1_3 :
    (cosetPoints.map (fun x => add x (shift 1 3))).Perm cosetPoints := by decide

theorem translate_1_6 :
    (cosetPoints.map (fun x => add x (shift 1 6))).Perm cosetPoints := by decide

theorem translate_2_3 :
    (cosetPoints.map (fun x => add x (shift 2 3))).Perm cosetPoints := by decide

theorem translate_2_6 :
    (cosetPoints.map (fun x => add x (shift 2 6))).Perm cosetPoints := by decide

theorem perm_sum {xs ys : List Int} (p : xs.Perm ys) : xs.sum = ys.sum := by
  induction p with
  | nil => rfl
  | cons x p ih => simp [ih]
  | swap x y z => simp only [List.sum_cons]; omega
  | trans p q hp hq => exact hp.trans hq

theorem coset_cancel (t : Site → Site) (f : Site → Int)
    (hp : (cosetPoints.map t).Perm cosetPoints)
    (hf : ∀ x ∈ cosetPoints, f (t x) = -f x) :
    (cosetPoints.map f).sum = 0 := by
  have hh : cosetPoints.map (fun x => f (t x)) = cosetPoints.map (fun x => -f x) := by
    exact List.map_congr_left hf
  have hs := perm_sum (hp.map f)
  rw [List.map_map] at hs
  change (cosetPoints.map (fun x => f (t x))).sum = (cosetPoints.map f).sum at hs
  rw [hh] at hs
  change (cosetPoints.map ((fun x : Int => -x) ∘ f)).sum = (cosetPoints.map f).sum at hs
  rw [← List.map_map] at hs
  generalize cosetPoints.map f = xs at *
  have hs' : (xs.map (fun x => -x)).sum = xs.sum := by
    simpa [List.map_map] using hs
  have hneg (xs : List Int) : (xs.map (fun x => -x)).sum = -xs.sum := by
    induction xs with
    | nil => simp
    | cons x xs ih => simp only [List.map_cons, List.sum_cons, ih]; omega
  rw [hneg] at hs'
  omega
theorem equal_volume : balance := by
  unfold balance
  decide

theorem positive_witness_slices :
    counts (hiWord false witness) = [3,1,4,5,0,0,5,0,3,3,1,1] := by decide

theorem negative_witness_slices :
    counts (hiWord true witness) = [5,0,3,3,0,1,3,1,4,5,0,0] := by decide

theorem seventh_difference :
    Int.ofNat (counts (hiWord false witness)).sum -
      Int.ofNat (counts (hiWord true witness)).sum = 1 := by
  rw [positive_witness_slices, negative_witness_slices]
  decide

#print axioms cancel_odd_roles
#print axioms local_shift_signs
#print axioms coset_cancel
#print axioms translate_0_3
#print axioms translate_0_6
#print axioms translate_1_3
#print axioms translate_1_6
#print axioms translate_2_3
#print axioms translate_2_6
#print axioms equal_volume
#print axioms positive_witness_slices
#print axioms negative_witness_slices
#print axioms seventh_difference
end SixDistance
