import RationalScale
namespace SixDistance
open FiniteConductance

private theorem sameDenAdd (a b d : Int) (hd : d ≠ 0) :
    Rat.divInt a d + Rat.divInt b d = Rat.divInt (a+b) d := by
  rw [Rat.divInt_add_divInt _ _ hd hd, ← Int.add_mul, Rat.divInt_mul_right hd]

private theorem sameDenSub (a b d : Int) (hd : d ≠ 0) :
    Rat.divInt a d - Rat.divInt b d = Rat.divInt (a-b) d := by
  rw [Rat.divInt_sub_divInt _ _ hd hd, ← Int.sub_mul, Rat.divInt_mul_right hd]

private theorem sumRatDiv (xs : List Int) (d : Int) (hd : d ≠ 0) :
    (xs.map (fun x => Rat.divInt x d)).sum = Rat.divInt xs.sum d := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons,List.sum_cons,ih,sameDenAdd _ _ _ hd]

def ratEdge (D : Int) (p : Nat → Rat) (ed : Edge) : Rat :=
  let x := Rat.divInt ed.load Q + (p ed.head-p ed.tail)
  Rat.divInt ed.weight D * x * x

def ratGraph (b : Bool) (R : Int) (f : Nat → Int) (e : Array Int)
    (p : Nat → Rat) : Rat :=
  ((graphEdges (hWeight b R) (hInverse b R) f e).map (ratEdge (C R) p)).sum

theorem directRatGapScale (D W : Int) (hW : W ≠ 0) (ed : Edge) (p : Nat → Rat)
    (ph : Nat → Int)
    (h₁ : Rat.divInt (ph ed.head) (W*Q) = p ed.head)
    (h₂ : Rat.divInt (ph ed.tail) (W*Q) = p ed.tail) :
    ratEdge D p ed = Rat.divInt (primal ph (ed.rescale W)) (D*(W*Q)*(W*Q)) := by
  have hQ : Q ≠ 0 := by decide
  have hwq : W*Q ≠ 0 := Int.mul_ne_zero hW hQ
  unfold ratEdge
  rw [← h₁, ← h₂, sameDenSub _ _ _ hwq]
  rw [← Rat.divInt_mul_left (n := ed.load) (d := Q) hW, sameDenAdd _ _ _ hwq]
  dsimp only
  rw [Rat.divInt_mul_divInt, Rat.divInt_mul_divInt]
  rfl

theorem ratGraphScale (b : Bool) (R W : Int) (f : Nat → Int) (load : Array Int)
    (p : Nat → Rat) (ph : Nat → Int) (hr : 0 < R) (hW : W ≠ 0)
    (hph : ∀ v ∈ sites, Rat.divInt (ph v) (W*Q) = p v) :
    ratGraph b R f load p =
      Rat.divInt (scaledEnergy b R W f load ph) (C R*(W*Q)*(W*Q)) := by
  have hD : C R ≠ 0 := by have h := Cp hr; omega
  have hQ : Q ≠ 0 := by decide
  have hWQ := Int.mul_ne_zero hW hQ
  have hDen := Int.mul_ne_zero (Int.mul_ne_zero hD hWQ) hWQ
  unfold ratGraph scaledEnergy sumBy
  rw [← sumRatDiv _ _ hDen]
  simp only [List.map_map,Function.comp_def]
  apply congrArg List.sum
  apply List.map_congr_left
  intro e he
  obtain ⟨d,hd,i,hi,rfl⟩ := edgeMem _ _ _ _ e he
  apply directRatGapScale _ _ hW
  · apply hph
    simpa [sites] using (advance_bound (i:=i) hd)
  · exact hph i hi

theorem physicalA (R : Int) (f : Nat → Int) (load : Array Int)
    (p : Nat → Rat) (hr : 0 < R) :
    ratGraph false R f load p =
      Rat.divInt (rationalEnergyNumerator false R f load p)
        (C R*((clearDen p : Int)*Q)*((clearDen p : Int)*Q)) := by
  have hW : ((clearDen p : Nat) : Int) ≠ 0 := by have h := clearDenPositive p; omega
  apply ratGraphScale _ _ _ _ _ _ _ hr hW
  intro v hv
  rw [Int.mul_comm _ Q]
  exact clearRational p v hv

theorem physicalB (R : Int) (f : Nat → Int) (load : Array Int)
    (p : Nat → Rat) (bpot : Nat → Int) (hr : 0 < R) :
    ratGraph true R f load (fun i => Rat.divInt (bpot i) Q) =
      Rat.divInt (originalUpperNumerator R f load bpot p)
        (C R*((clearDen p : Int)*Q)*((clearDen p : Int)*Q)) := by
  have hW : ((clearDen p : Nat) : Int) ≠ 0 := by have h := clearDenPositive p; omega
  apply ratGraphScale _ _ _ _ _ _ _ hr hW
  intro v _
  exact Rat.divInt_mul_left hW

private theorem divLift {a b d : Int} (h : a < b) (hd : 0 < d) :
    Rat.divInt a d < Rat.divInt b d := by
  rw [Rat.divInt_eq_div, Rat.divInt_eq_div]
  have hh : (a : Rat) < (b : Rat) := Rat.intCast_lt_intCast.mpr h
  have hp : (0 : Rat) < (d : Rat) := Rat.intCast_lt_intCast.mpr hd
  exact Rat.mul_lt_mul_of_pos_right hh (Rat.inv_pos.mpr hp)

private theorem interpretGap {a b d k m g : Int} (hd : 0 < d) (hk : 0 < k)
    (hh : m*(k*b+g*d) < k*a+g*d) :
    Rat.divInt m 1*(Rat.divInt b d+Rat.divInt g k) <
      Rat.divInt a d+Rat.divInt g k := by
  have hd0 : d ≠ 0 := by omega
  have hk0 : k ≠ 0 := by omega
  rw [Rat.divInt_add_divInt _ _ hd0 hk0, Rat.divInt_add_divInt _ _ hd0 hk0,
    Rat.divInt_mul_divInt, Int.one_mul]
  apply divLift _ (Int.mul_pos hd hk)
  simpa only [Int.mul_comm k b, Int.mul_comm k a] using hh

def geomDen (p : Nat → Rat) (R : Int) := C R*((clearDen p : Int)*Q)*((clearDen p : Int)*Q)

theorem geomDenPos (p : Nat → Rat) (R : Int) (hR : 0 < R) : 0 < geomDen p R := by
  have hW : (0 : Int) < (clearDen p : Int) := by have h := clearDenPositive p; omega
  have hQ : 0 < Q := by decide
  exact Int.mul_pos (Int.mul_pos (Cp hR) (Int.mul_pos hW hQ)) (Int.mul_pos hW hQ)

theorem backgroundScale (p : Nat → Rat) (R n : Int) :
    1728*n*geomDen p R = normScale p*(C R*den n) := by
  unfold geomDen normScale den
  grind

theorem physicalAxis12 (p : Nat → Rat) :
    Rat.divInt 12 1*(ratGraph true 200000 flow0 e0
      (fun v => Rat.divInt (potential0 v) Q) + Rat.divInt (1728*3) 100000) <
    ratGraph false 200000 flow0 e0 p + Rat.divInt (1728*3) 100000 := by
  rw [physicalA _ _ _ _ (by decide), physicalB _ _ _ p _ (by decide)]
  apply interpretGap (geomDenPos p 200000 (by decide)) (by decide)
  rw [backgroundScale p 200000 3]
  exact rationalAxis12 p

theorem physicalAxis60 (p : Nat → Rat) :
    Rat.divInt 60 1*ratGraph true 1000000 flow0 e0
       (fun v => Rat.divInt (potential0 v) Q) <
    ratGraph false 1000000 flow0 e0 p := by
  rw [physicalA _ _ _ _ (by decide), physicalB _ _ _ p _ (by decide), Rat.divInt_mul_divInt, Int.one_mul]
  apply divLift _ (geomDenPos p 1000000 (by decide))
  simpa using rationalAxis60 p

#print axioms physicalAxis12
#print axioms physicalAxis60
theorem physicalPlane12 (p : Nat → Rat) :
    Rat.divInt 12 1*(ratGraph true 200000 flow1 e1
      (fun v => Rat.divInt (potential1 v) Q) + Rat.divInt (1728*2) 100000) <
    ratGraph false 200000 flow1 e1 p + Rat.divInt (1728*2) 100000 := by
  rw [physicalA _ _ _ _ (by decide), physicalB _ _ _ p _ (by decide)]
  apply interpretGap (geomDenPos p 200000 (by decide)) (by decide)
  rw [backgroundScale p 200000 2]
  exact rationalPlane12 p

theorem physicalPlane60 (p : Nat → Rat) :
    Rat.divInt 60 1*ratGraph true 1000000 flow1 e1
       (fun v => Rat.divInt (potential1 v) Q) <
    ratGraph false 1000000 flow1 e1 p := by
  rw [physicalA _ _ _ _ (by decide), physicalB _ _ _ p _ (by decide), Rat.divInt_mul_divInt, Int.one_mul]
  apply divLift _ (geomDenPos p 1000000 (by decide))
  simpa using rationalPlane60 p

#print axioms physicalPlane12
#print axioms physicalPlane60
#print axioms physicalA
#print axioms physicalB
end SixDistance
