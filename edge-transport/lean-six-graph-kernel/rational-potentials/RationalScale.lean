import EndToEnd

namespace FiniteConductance

def Edge.rescale (W : Int) (e : Edge) : Edge :=
  { e with load := W*e.load, flux := W*e.flux }

theorem rescaleDiv (es : List Edge) (W : Int) (v : Nat) :
    div (es.map (Edge.rescale W)) v = W * div es v := by
  unfold div sumBy
  rw [List.map_map]
  change (es.map (fun e => incoming (e.rescale W) v - outgoing (e.rescale W) v)).sum =
     W * (es.map (fun e => incoming e v - outgoing e v)).sum
  change sumBy es (fun e => incoming (e.rescale W) v - outgoing (e.rescale W) v) =
    W * sumBy es (fun e => incoming e v - outgoing e v)
  rw [← sumBy_scale]
  apply congrArg List.sum
  apply List.map_congr_left
  intro e _
  have hi : incoming (e.rescale W) v = W*incoming e v := by
    change (if v = e.head then W*e.flux else 0) = W*(if v = e.head then e.flux else 0)
    split <;> simp
  have ho : outgoing (e.rescale W) v = W*outgoing e v := by
    change (if v = e.tail then W*e.flux else 0) = W*(if v = e.tail then e.flux else 0)
    split <;> simp
  rw [hi,ho,Int.mul_sub]

theorem rescaleDual (es : List Edge) (W D : Int) :
    sumBy (es.map (Edge.rescale W)) (dual D) = (W*W)*sumBy es (dual D) := by
  rw [← sumBy_scale]
  unfold sumBy
  rw [List.map_map]
  apply congrArg List.sum
  apply List.map_congr_left
  intro e _
  unfold Function.comp dual Edge.rescale
  grind

theorem rescaledWeakDuality (vs : List Nat) (es : List Edge)
    (p : Nat → Int) (D W : Int)
    (hD : 0 < D) (hn : vs.Nodup)
    (hv : ∀ e ∈ es, e.tail ∈ vs ∧ e.head ∈ vs)
    (hz : ∀ v ∈ vs, div es v = 0)
    (hc : ∀ e ∈ es, 0 < e.weight ∧ e.weight*e.inverseWeight = D*D) :
    (W*W)*sumBy es (dual D) ≤ sumBy (es.map (Edge.rescale W)) (primal p) := by
  rw [← rescaleDual]
  apply weakDuality vs _ p D hD hn
  · intro e he
    obtain ⟨e0,he0,rfl⟩ := List.mem_map.mp he
    exact hv e0 he0
  · intro v h
    rw [rescaleDiv, hz v h, Int.mul_zero]
  · intro e he
    obtain ⟨e0,he0,rfl⟩ := List.mem_map.mp he
    exact hc e0 he0

-- Exact homogeneity of the primal witness when its potential is scaled along with the load.
theorem rescalePrimal (es : List Edge) (W : Int) (p : Nat → Int) :
    sumBy (es.map (Edge.rescale W)) (primal (fun v => W*p v)) =
      (W*W)*sumBy es (primal p) := by
  rw [← sumBy_scale]
  unfold sumBy
  rw [List.map_map]
  apply congrArg List.sum
  apply List.map_congr_left
  intro e _
  unfold Function.comp primal grad Edge.rescale
  grind

#print axioms rescaledWeakDuality
#print axioms rescalePrimal
end FiniteConductance

namespace SixDistance
open FiniteConductance

def natProduct : List Nat → Nat
  | [] => 1
  | x :: xs => x * natProduct xs

theorem productDenPos (vs : List Nat) (d : Nat → Nat)
    (h : ∀ v ∈ vs, 0 < d v) : 0 < natProduct (vs.map d) := by
  induction vs with
  | nil => change 0 < 1; decide
  | cons x xs ih =>
    change 0 < d x * natProduct (xs.map d)
    exact Nat.mul_pos (h x (by simp)) (ih (fun v hv => h v (by simp [hv])))

theorem dvdProductDen (vs : List Nat) (d : Nat → Nat)
    (v : Nat) (h : v ∈ vs) : d v ∣ natProduct (vs.map d) := by
  induction vs with
  | nil => simp at h
  | cons x xs ih =>
    change d v ∣ d x * natProduct (xs.map d)
    rcases List.mem_cons.mp h with hv | hv
    · subst x
      exact Nat.dvd_mul_right _ _
    · exact Nat.dvd_mul_left_of_dvd (ih hv) _

def clearDen (p : Nat → Rat) : Nat := natProduct (sites.map (fun v => (p v).den))
def clearPot (p : Nat → Rat) (v : Nat) : Int :=
  Q * ((clearDen p / (p v).den : Nat) : Int) * (p v).num

theorem clearDenPositive (p : Nat → Rat) : 0 < clearDen p := by
  exact productDenPos _ _ (fun v _ => Nat.pos_of_ne_zero (p v).den_nz)

theorem clearRational (p : Nat → Rat) (v : Nat) (hv : v ∈ sites) :
    Rat.divInt (clearPot p v) (Q*(clearDen p : Int)) = p v := by
  have hd : (p v).den ∣ clearDen p := dvdProductDen _ _ _ hv
  have hh := Nat.div_mul_cancel hd
  have hi : ((clearDen p / (p v).den : Nat) : Int) * ((p v).den : Int) =
      (clearDen p : Int) := by simpa using congrArg Int.ofNat hh
  let k : Int := (clearDen p / (p v).den : Nat)
  have heq : k * ((p v).den : Int) = (clearDen p : Int) := hi
  have hk : k ≠ 0 := by
    intro h
    rw [h, Int.zero_mul] at heq
    have hpos := clearDenPositive p
    omega
  have hQk : Q*k ≠ 0 := by
    unfold Q
    grind
  unfold clearPot
  change Rat.divInt ((Q*k)*(p v).num) (Q*(clearDen p : Int)) = p v
  rw [← heq, ← Int.mul_assoc, Rat.divInt_mul_left hQk, Rat.num_divInt_den]

def scaledEnergy (b : Bool) (R W : Int) (f : Nat → Int) (e : Array Int)
    (p : Nat → Int) : Int :=
  sumBy ((graphEdges (hWeight b R) (hInverse b R) f e).map (Edge.rescale W)) (primal p)

theorem harmonicDualIdentity (f p : Nat → Int) (e : Array Int) (R : Int)
    (hv : sites.all (checkVertex f p e) = true) :
    sumBy (graphEdges (hWeight false R) (hInverse false R) f e) (dual (C R)) =
      C R*sumBy sites (dualRow f e) := by
  rw [sumEdges, sumBy_comm dirs sites, ← sumBy_scale]
  apply congrArg List.sum
  apply List.map_congr_left
  intro i hi
  change sumBy dirs _ = C R*sumBy dirs _
  rw [← sumBy_scale]
  apply congrArg List.sum
  apply List.map_congr_left
  intro d hd
  change 2*C R*q f i d*(Q*e[d]!) - hInverse false R i d*q f i d*q f i d =
    C R*(2*Q*e[d]!*q f i d - q f i d*q f i d)
  have hs := List.all_eq_true.mp hv i hi
  simp only [checkVertex, Bool.and_eq_true, beq_iff_eq, List.all_eq_true, Bool.or_eq_true] at hs
  rcases (hs.2 d hd).1 with h | h
  · have hh : hInverse false R i d = C R := by simp [hInverse,h.1,h.2]
    rw [hh]
    grind
  · simp [h]

theorem scaledLower (f p : Nat → Int) (e : Array Int) (phi : Nat → Int)
    (R W : Int) (hp : 0 < R) (hv : sites.all (checkVertex f p e) = true) :
    (W*W)*(C R * sumBy sites (dualRow f e)) ≤ scaledEnergy false R W f e phi := by
  rw [← harmonicDualIdentity f p e R hv]
  apply rescaledWeakDuality sites _ _ (C R) W (Cp hp) List.nodup_range
  · intro ed he
    obtain ⟨d,hd,i,hi,rfl⟩ := edgeMem _ _ _ _ ed he
    exact ⟨hi, by simpa [sites] using (advance_bound (i:=i) hd)⟩
  · intro v hh
    rw [divRow _ _ _ _ hh]
    have h := List.all_eq_true.mp hv v hh
    simp only [checkVertex, Bool.and_eq_true, beq_iff_eq] at h
    exact h.1
  · intro ed he
    obtain ⟨d,_,i,_,rfl⟩ := edgeMem _ _ _ _ ed he
    exact hWeights false R hp i d

theorem scaledUpper (f p : Nat → Int) (e : Array Int) (R W : Int)
    (hv : sites.all (checkVertex f p e) = true) :
    scaledEnergy true R W f e (fun i => W*p i) ≤
      (W*W)*((2*(R+1))*sumBy sites (primalRow p e)) := by
  unfold scaledEnergy
  rw [rescalePrimal]
  apply Int.mul_le_mul_of_nonneg_left (harmonicUpper f p e R hv)
  by_cases h : 0 ≤ W
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos (by omega) (by omega)

theorem scaleStrict {H L U A B K M Z : Int} (hH : 0 < H) (hK : 0 ≤ K)
    (hM : 0 ≤ M) (lo : H*L ≤ A) (up : B ≤ H*U)
    (gap : M*(K*U+Z) < K*L+Z) :
    M*(K*B+H*Z) < K*A+H*Z := by
  have h₁ := Int.mul_le_mul_of_nonneg_left up hK
  have h₂ := Int.mul_le_mul_of_nonneg_left lo hK
  have hu : K*B+H*Z ≤ K*(H*U)+H*Z := by omega
  have hl : K*(H*L)+H*Z ≤ K*A+H*Z := by omega
  calc
    _ ≤ M*(K*(H*U)+H*Z) := Int.mul_le_mul_of_nonneg_left hu hM
    _ = H*(M*(K*U+Z)) := by grind
    _ < H*(K*L+Z) := Int.mul_lt_mul_of_pos_left gap hH
    _ = K*(H*L)+H*Z := by grind
    _ ≤ _ := hl

def rationalEnergyNumerator (b : Bool) (R : Int) (f : Nat → Int) (e : Array Int)
    (p : Nat → Rat) : Int :=
  scaledEnergy b R ((clearDen p : Nat) : Int) f e (clearPot p)

-- Evaluate the original B witness at the same denominator as the arbitrary rational A potential.
def originalUpperNumerator (R : Int) (f : Nat → Int) (e : Array Int)
    (bpot : Nat → Int) (p : Nat → Rat) : Int :=
  scaledEnergy true R ((clearDen p : Nat) : Int) f e (fun i => (clearDen p : Int)*bpot i)

def normScale (p : Nat → Rat) : Int := (clearDen p : Int)*(clearDen p : Int)

theorem normScalePos (p : Nat → Rat) : 0 < normScale p := by
  have h : (0 : Int) < (clearDen p : Int) := by have hp := clearDenPositive p; omega
  exact Int.mul_pos h h

theorem rationalAxis12 (p : Nat → Rat) :
    100000*rationalEnergyNumerator false 200000 flow0 e0 p + normScale p*(C 200000*den 3) >
    12*(100000*originalUpperNumerator 200000 flow0 e0 potential0 p + normScale p*(C 200000*den 3)) := by
  have hl := scaledLower flow0 potential0 e0 (clearPot p) 200000 (clearDen p)
    (by decide) checked0.1
  have hu := scaledUpper flow0 potential0 e0 200000 (clearDen p) checked0.1
  change normScale p*(C 200000*(sites.map (dualRow flow0 e0)).sum) ≤
    rationalEnergyNumerator false 200000 flow0 e0 p at hl
  change originalUpperNumerator 200000 flow0 e0 potential0 p ≤
    normScale p*((2*(200000+1))*(sites.map (primalRow potential0 e0)).sum) at hu
  rw [checked0.2.1] at hl
  rw [checked0.2.2] at hu
  exact scaleStrict (normScalePos p) (by decide) (by decide) hl hu (by decide)

#print axioms rationalAxis12
theorem rationalAxis60 (p : Nat → Rat) :
    1*rationalEnergyNumerator false 1000000 flow0 e0 p + normScale p*(0) >
    60*(1*originalUpperNumerator 1000000 flow0 e0 potential0 p + normScale p*(0)) := by
  have hl := scaledLower flow0 potential0 e0 (clearPot p) 1000000 (clearDen p)
    (by decide) checked0.1
  have hu := scaledUpper flow0 potential0 e0 1000000 (clearDen p) checked0.1
  change normScale p*(C 1000000*(sites.map (dualRow flow0 e0)).sum) ≤
    rationalEnergyNumerator false 1000000 flow0 e0 p at hl
  change originalUpperNumerator 1000000 flow0 e0 potential0 p ≤
    normScale p*((2*(1000000+1))*(sites.map (primalRow potential0 e0)).sum) at hu
  rw [checked0.2.1] at hl
  rw [checked0.2.2] at hu
  exact scaleStrict (normScalePos p) (by decide) (by decide) hl hu (by decide)

#print axioms rationalAxis60
theorem rationalPlane12 (p : Nat → Rat) :
    100000*rationalEnergyNumerator false 200000 flow1 e1 p + normScale p*(C 200000*den 2) >
    12*(100000*originalUpperNumerator 200000 flow1 e1 potential1 p + normScale p*(C 200000*den 2)) := by
  have hl := scaledLower flow1 potential1 e1 (clearPot p) 200000 (clearDen p)
    (by decide) checked1.1
  have hu := scaledUpper flow1 potential1 e1 200000 (clearDen p) checked1.1
  change normScale p*(C 200000*(sites.map (dualRow flow1 e1)).sum) ≤
    rationalEnergyNumerator false 200000 flow1 e1 p at hl
  change originalUpperNumerator 200000 flow1 e1 potential1 p ≤
    normScale p*((2*(200000+1))*(sites.map (primalRow potential1 e1)).sum) at hu
  rw [checked1.2.1] at hl
  rw [checked1.2.2] at hu
  exact scaleStrict (normScalePos p) (by decide) (by decide) hl hu (by decide)

#print axioms rationalPlane12
theorem rationalPlane60 (p : Nat → Rat) :
    1*rationalEnergyNumerator false 1000000 flow1 e1 p + normScale p*(0) >
    60*(1*originalUpperNumerator 1000000 flow1 e1 potential1 p + normScale p*(0)) := by
  have hl := scaledLower flow1 potential1 e1 (clearPot p) 1000000 (clearDen p)
    (by decide) checked1.1
  have hu := scaledUpper flow1 potential1 e1 1000000 (clearDen p) checked1.1
  change normScale p*(C 1000000*(sites.map (dualRow flow1 e1)).sum) ≤
    rationalEnergyNumerator false 1000000 flow1 e1 p at hl
  change originalUpperNumerator 1000000 flow1 e1 potential1 p ≤
    normScale p*((2*(1000000+1))*(sites.map (primalRow potential1 e1)).sum) at hu
  rw [checked1.2.1] at hl
  rw [checked1.2.2] at hu
  exact scaleStrict (normScalePos p) (by decide) (by decide) hl hu (by decide)

#print axioms rationalPlane60
#print axioms clearRational
#print axioms scaledLower
#print axioms scaledUpper
end SixDistance
