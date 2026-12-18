import Std
namespace SixDistance.Shift
def sq (a : Nat) : Bool := a%4 < 2
theorem move6 (a : Nat) : sq (((a+6)%12)/3) = !sq (a/3) := by
  unfold sq
  have hh : (((a + 6) % 12) / 3) % 4 < 2 ↔ ¬ (a / 3) % 4 < 2 := by omega
  by_cases h : (a / 3) % 4 < 2
  · have hn : ¬ (((a+6)%12)/3)%4 < 2 := by omega
    simp only [h, hn, decide_true, decide_false, Bool.not_true]
  · have ht : (((a+6)%12)/3)%4 < 2 := by omega
    simp only [h, ht, decide_true, decide_false, Bool.not_false]
theorem parity3 (a : Nat) : ((((a+3)%12)/3)%2) = 1-(a/3)%2 := by omega
theorem parity6 (a : Nat) : ((((a+6)%12)/3)%2) = (a/3)%2 := by omega
theorem residue (a k : Nat) : ((a+3*k)%12)%3 = a%3 := by omega
theorem move_assoc (a b k : Nat) : (((a+3*k)%12+b)%12) = (((a+b)%12+3*k)%12) := by omega
abbrev Site := Nat × Nat × Nat
def add (a b : Site) : Site :=
  ((a.1+b.1)%12, (a.2.1+b.2.1)%12, (a.2.2+b.2.2)%12)
def addr (x : Site) : Nat := x.1%3 + 3*(x.2.1%3) + 9*(x.2.2%3)
def role (x : Site) : Nat :=
  (( "300111111200232200200212213".toList[addr x]!).toNat - '0'.toNat)
def mode (r : Nat) (x : Site) : Bool :=
  if r == 0 then sq (x.1/3)
  else if r == 1 then sq (x.2.1/3)
  else if r == 2 then sq (x.2.2/3)
  else ((x.1/3+x.2.1/3+x.2.2/3)%2 == 0)
def plus (x : Site) : Bool :=
  ("--+--+++---+-++++-++-++----".toList[addr x]! == '+') == mode (role x) x
def shift (i n : Nat) : Site :=
  if i == 0 then (n,0,0) else if i == 1 then (0,n,0) else (0,0,n)

theorem site_flip6 (i r x y z : Nat) (hi : i < 3) (hr : r < 4)
    (hx : x < 12) (hy : y < 12) (hz : z < 12) :
    mode r (add (x,y,z) (shift i 6)) = (mode r (x,y,z) != (r == i)) := by
  have is : i=0 ∨ i=1 ∨ i=2 := by omega
  have rs : r=0 ∨ r=1 ∨ r=2 ∨ r=3 := by omega
  rcases is with rfl|rfl|rfl <;> rcases rs with rfl|rfl|rfl|rfl <;>
    simp [mode, add, shift, Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy,
      Nat.mod_eq_of_lt hz] <;> first | exact move6 x | exact move6 y | exact move6 z | (rw [Bool.eq_iff_iff]; simp; omega)

theorem site_flip3 (i r x y z : Nat) (hi : i < 3) (hr : r < 4) (hne : r ≠ i)
    (hx : x < 12) (hy : y < 12) (hz : z < 12) :
    mode r (add (x,y,z) (shift i 3)) = (mode r (x,y,z) != (r == 3)) := by
  have is : i=0 ∨ i=1 ∨ i=2 := by omega
  have rs : r=0 ∨ r=1 ∨ r=2 ∨ r=3 := by omega
  rcases is with rfl|rfl|rfl <;> rcases rs with rfl|rfl|rfl|rfl <;>
    simp_all [mode, add, shift, Nat.mod_eq_of_lt hx, Nat.mod_eq_of_lt hy,
      Nat.mod_eq_of_lt hz] <;> rw [Bool.eq_iff_iff] <;> simp <;> omega

theorem address_shift (i n x y z : Nat) (hi : i < 3) :
    addr (add (x,y,z) (shift i (3*n))) = addr (x,y,z) := by
  have is : i=0 ∨ i=1 ∨ i=2 := by omega
  rcases is with rfl|rfl|rfl <;> simp [addr, add, shift] <;> omega


theorem xor_sign (a b c : Bool) : (a == (b != c)) = ((a == b) != c) := by
  cases a <;> cases b <;> cases c <;> decide

theorem label_flip6 (i x y z : Nat) (hi : i < 3)
    (hx : x < 12) (hy : y < 12) (hz : z < 12)
    (hr : role (x,y,z) < 4) :
    plus (add (x,y,z) (shift i 6)) = (plus (x,y,z) != (role (x,y,z) == i)) := by
  have ha := address_shift i 2 x y z hi
  have he : role (add (x,y,z) (shift i 6)) = role (x,y,z) := by
    unfold role
    rw [ha]
  unfold plus
  rw [ha, he, site_flip6 i _ x y z hi hr hx hy hz, xor_sign]

theorem label_flip3 (i x y z : Nat) (hi : i < 3)
    (hx : x < 12) (hy : y < 12) (hz : z < 12)
    (hr : role (x,y,z) < 4) (hn : role (x,y,z) ≠ i) :
    plus (add (x,y,z) (shift i 3)) = (plus (x,y,z) != (role (x,y,z) == 3)) := by
  have ha := address_shift i 1 x y z hi
  have he : role (add (x,y,z) (shift i 3)) = role (x,y,z) := by
    unfold role
    rw [ha]
  unfold plus
  rw [ha, he, site_flip3 i _ x y z hi hr hn hx hy hz, xor_sign]


theorem bounded_role (x y z : Nat) : role (x,y,z) < 4 := by
  have h : addr (x,y,z) < 27 := by unfold addr; simp; omega
  have hd : addr (x,y,z) = 0 ∨ addr (x,y,z) = 1 ∨ addr (x,y,z) = 2 ∨ addr (x,y,z) = 3 ∨ addr (x,y,z) = 4 ∨ addr (x,y,z) = 5 ∨ addr (x,y,z) = 6 ∨ addr (x,y,z) = 7 ∨ addr (x,y,z) = 8 ∨ addr (x,y,z) = 9 ∨ addr (x,y,z) = 10 ∨ addr (x,y,z) = 11 ∨ addr (x,y,z) = 12 ∨ addr (x,y,z) = 13 ∨ addr (x,y,z) = 14 ∨ addr (x,y,z) = 15 ∨ addr (x,y,z) = 16 ∨ addr (x,y,z) = 17 ∨ addr (x,y,z) = 18 ∨ addr (x,y,z) = 19 ∨ addr (x,y,z) = 20 ∨ addr (x,y,z) = 21 ∨ addr (x,y,z) = 22 ∨ addr (x,y,z) = 23 ∨ addr (x,y,z) = 24 ∨ addr (x,y,z) = 25 ∨ addr (x,y,z) = 26 := by omega
  rcases hd with hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh|hh <;> unfold role <;> rw [hh] <;> decide

theorem add_shift_comm (i n : Nat) (x d : Site) (hi : i<3) :
    add (add x (shift i (3*n))) d = add (add x d) (shift i (3*n)) := by
  rcases x with ⟨x,y,z⟩
  rcases d with ⟨a,b,c⟩
  have is : i=0 ∨ i=1 ∨ i=2 := by omega
  rcases is with rfl|rfl|rfl <;> simp [add,shift,Prod.mk.injEq] <;>
    omega


theorem offset_flip6 (i : Nat) (x d : Site) (hi : i<3) :
    plus (add (add x (shift i 6)) d) =
      (plus (add x d) != (role (add x d) == i)) := by
  have hc := add_shift_comm i 2 x d hi
  rw [hc]
  have hx : (add x d).1 < 12 := Nat.mod_lt _ (by decide)
  have hy : (add x d).2.1 < 12 := Nat.mod_lt _ (by decide)
  have hz : (add x d).2.2 < 12 := Nat.mod_lt _ (by decide)
  generalize add x d = s at hx hy hz ⊢
  rcases s with ⟨a,b,c⟩
  exact label_flip6 i a b c hi hx hy hz (bounded_role a b c)

theorem offset_flip3 (i : Nat) (x d : Site) (hi : i<3)
    (hn : role (add x d) ≠ i) :
    plus (add (add x (shift i 3)) d) =
      (plus (add x d) != (role (add x d) == 3)) := by
  have hc := add_shift_comm i 1 x d hi
  rw [hc]
  have hx : (add x d).1 < 12 := Nat.mod_lt _ (by decide)
  have hy : (add x d).2.1 < 12 := Nat.mod_lt _ (by decide)
  have hz : (add x d).2.2 < 12 := Nat.mod_lt _ (by decide)
  generalize add x d = s at hx hy hz hn ⊢
  rcases s with ⟨a,b,c⟩
  exact label_flip3 i a b c hi hx hy hz (bounded_role a b c) hn

theorem role_coset (y u d : Site)
    (h1 : u.1%3=0) (h2 : u.2.1%3=0) (h3 : u.2.2%3=0) :
    role (add (add y u) d) = role (add y d) := by
  rcases y with ⟨x,y,z⟩
  rcases u with ⟨u,v,w⟩
  rcases d with ⟨a,b,c⟩
  unfold role
  have h : addr (add (add (x,y,z) (u,v,w)) (a,b,c)) = addr (add (x,y,z) (a,b,c)) := by
    simp [addr, add] at *
    omega
  rw [h]

#print axioms offset_flip6
#print axioms offset_flip3
#print axioms role_coset
#print axioms bounded_role
#print axioms add_shift_comm
#print axioms label_flip6
#print axioms label_flip3
#print axioms site_flip6
#print axioms site_flip3
#print axioms address_shift
#print axioms move_assoc
end SixDistance.Shift
