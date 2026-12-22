import Std

namespace Cuts

-- Positions are the offsets of the terms in the expanded identity.
abbrev Term := Nat × Int

def subtotal (b : List Term) : Int :=
  (b.map Prod.snd).sum

def before (k : Nat) (b : List Term) : Int :=
  ((b.filter (fun z => z.1 < k)).map Prod.snd).sum

def crosses (k : Nat) (b : List Term) : Prop :=
  (∃ u ∈ b, u.1 < k) ∧ (∃ v ∈ b, k ≤ v.1)

theorem leftOnly (k : Nat) (b : List Term) (h : ∀ u ∈ b, u.1 < k) :
    before k b = subtotal b := by
  induction b with
  | nil => rfl
  | cons x xs ih =>
    have e := h x (by simp)
    specialize ih (fun u hu => h u (by simp [hu]))
    simp [before, subtotal, e] at ih ⊢
    exact ih

theorem rightOnly (k : Nat) (b : List Term) (h : ∀ u ∈ b, k ≤ u.1) :
    before k b = 0 := by
  induction b with
  | nil => rfl
  | cons x xs ih =>
    have e := Nat.not_lt.mpr (h x (by simp))
    specialize ih (fun u hu => h u (by simp [hu]))
    simp [before, e] at ih ⊢
    exact ih

theorem crossing (k : Nat) (b : List Term) (hz : subtotal b = 0)
    (h : before k b ≠ 0) : crosses k b := by
  constructor
  · apply Classical.byContradiction
    intro he
    exact h (rightOnly k b (fun u hu => Nat.le_of_not_gt
      (fun hlt => he ⟨u,hu,hlt⟩)))
  · apply Classical.byContradiction
    intro he
    exact h ((leftOnly k b (fun v hv => Nat.lt_of_not_ge
      (fun hge => he ⟨v,hv,hge⟩))).trans hz)

theorem someCrosses (k : Nat) (groups : List (List Term))
    (hzero : ∀ b ∈ groups, subtotal b = 0)
    (hne : before k groups.flatten ≠ 0) :
    ∃ b ∈ groups, crosses k b := by
  induction groups with
  | nil => exact False.elim (hne rfl)
  | cons b bs ih =>
    by_cases e : before k b = 0
    · have he : before k (b :: bs).flatten = before k b + before k bs.flatten := by
        simp [before]
      rw [he, e, Int.zero_add] at hne
      obtain ⟨g,hg,hc⟩ := ih (fun g hg => hzero g (by simp [hg])) hne
      exact ⟨g,by simp [hg],hc⟩
    · exact ⟨b,by simp,crossing k b (hzero b (by simp)) e⟩

-- F(j) is 3^end D_(a+j) and r(j) is 3^end Q_(a+j).
def partialSum (F r : Nat → Int) : Nat → Int
  | 0 => F 0
  | j+1 => partialSum F r j + 2^j * r j

theorem telescoping (F r : Nat → Int) (L : Nat)
    (step : ∀ i < L, 2 * F (i+1) = F i + r i)
    (j : Nat) (hj : j ≤ L) : partialSum F r j = 2^j * F j := by
  induction j with
  | zero => simp [partialSum]
  | succ i ih =>
    rw [partialSum, ih (by omega), ← Int.mul_add, ← step i (by omega),
        Int.pow_succ, Int.mul_assoc]

theorem cutCertificate (F r : Nat → Int) (L : Nat)
    (step : ∀ i < L, 2 * F (i+1) = F i + r i)
    (groups : List (List Term))
    (hz : ∀ b ∈ groups, subtotal b = 0)
    (j : Nat) (hj : j ≤ L)
    (hex : before j groups.flatten = partialSum F r j)
    (hn : F j ≠ 0) : ∃ b ∈ groups, crosses j b := by
  apply someCrosses j groups hz
  rw [hex, telescoping F r L step j hj]
  exact Int.mul_ne_zero (Int.pow_ne_zero (by decide)) hn

#print axioms cutCertificate
end Cuts
