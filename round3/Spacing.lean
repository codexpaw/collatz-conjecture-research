import Std
namespace Spacing

def step (x : Nat) := if x%2 = 0 then x/2 else (3*x+1)/2
def run (x : Nat) : Nat → Nat
  | 0 => x
  | n+1 => step (run x n)
def bit (x : Nat) := x%2
def odds (x : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => odds x n + bit (run x n)
def offset (x : Nat) : Nat → Nat
  | 0 => 0
  | n+1 => 3^bit (run x n) * offset x n + 2^n * bit (run x n)

theorem affine (x n : Nat) :
    2^n * run x n = 3^odds x n * x + offset x n := by
  induction n with
  | zero => simp [run, odds, offset]
  | succ n ih =>
    have h (y : Nat) : 2 * step y = 3^bit y * y + bit y := by
      unfold bit step
      split
      · rename_i he
        rw [he]
        simp
        omega
      · rw [show y%2=1 by omega]
        simp
        omega
    rw [Nat.pow_succ, run, Nat.mul_assoc, h, Nat.mul_add,
        Nat.mul_left_comm (2^n) (3^bit (run x n)), ih, Nat.mul_add,
        odds, offset, Nat.pow_add, Nat.add_assoc]
    congr 1
    ac_rfl

-- Two different sources reaching the very same target with the same clock and weight.
theorem gap {x y n k : Nat} (h : x < y) (h₁ : odds x n = k)
    (h₂ : odds y n = k) (meet : run x n = run y n) :
    offset y n + 3^k ≤ offset x n := by
  have a := affine x n
  have b := affine y n
  rw [meet, h₁] at a
  rw [h₂] at b
  have e : 3^k * (x+1) ≤ 3^k * y := Nat.mul_le_mul_left _ h
  rw [Nat.mul_add, Nat.mul_one] at e
  omega

-- A sorted family of distinct positive sources ends at z. No a priori bound on z.
theorem packing (n k z R : Nat) (xs : List Nat)
    (sorted : xs.Pairwise (· < ·))
    (bounded : ∀ x ∈ xs, odds x n = k ∧ run x n = z ∧ offset x n ≤ R) :
    (xs.length - 1) * 3^k ≤ R := by
  induction xs generalizing R with
  | nil => simp
  | cons x xs ih =>
    have hx := bounded x (by simp)
    obtain ⟨hs, ht⟩ := List.pairwise_cons.mp sorted
    have less : ∀ y ∈ xs, offset y n + 3^k ≤ R := by
      intro y hy
      have h := bounded y (by simp [hy])
      exact Nat.le_trans (gap (hs y hy) hx.1 h.1 (hx.2.1.trans h.2.1.symm)) hx.2.2
    have sub := ih (R - 3^k) ht (by
      intro y hy
      have h := bounded y (by simp [hy])
      exact ⟨h.1, h.2.1, by have := less y hy; omega⟩)
    cases xs with
    | nil => simp
    | cons y ys =>
      have hy := less y (by simp)
      simp only [List.length_cons, Nat.add_sub_cancel] at sub ⊢
      rw [Nat.succ_mul]
      omega

-- On any whole number of laps, primitive three-term reduction cancels the seed.
theorem lap {x n : Nat} (cycle : run x n = x) :
    offset x n = (2^n - 3^odds x n) * x := by
  have h := affine x n
  rw [cycle] at h
  rw [Nat.sub_mul]
  omega

#print axioms affine
#print axioms packing
#print axioms lap
end Spacing
