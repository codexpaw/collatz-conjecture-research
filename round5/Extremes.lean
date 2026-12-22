import Std
namespace Extremes

def T (x : Nat) := if x % 2 = 0 then x / 2 else (3*x+1)/2

def run (x : Nat) : Nat → Nat
  | 0 => x
  | i+1 => run (T x) i

theorem powers (m j : Nat) (hj : j ≤ m) : run (2^m) j = 2^(m-j) := by
  induction j generalizing m with
  | zero => simp [run]
  | succ j ih =>
    cases m with
    | zero => omega
    | succ m =>
      have h : T (2^(m+1)) = 2^m := by
        rw [Nat.pow_succ]
        unfold T
        split <;> omega
      rw [run,h,ih m (by omega),Nat.succ_sub_succ]

def seed (n : Nat) := (4^n - 1)/3

theorem formula (n : Nat) : 3 * seed n + 1 = 4^n := by
  induction n with
  | zero => decide
  | succ n ih =>
    unfold seed at *
    rw [Nat.pow_succ]
    omega

theorem first (n : Nat) :
    seed (n+1) % 2 = 1 ∧ T (seed (n+1)) = 2^(2*n+1) := by
  have h := formula (n+1)
  rw [Nat.pow_succ] at h
  have e : seed (n+1) % 2 = 1 := by omega
  refine ⟨e,?_⟩
  unfold T
  rw [Nat.pow_succ, Nat.pow_mul]
  change (if _ then _ else _) = 4^n * 2
  rw [ite_eq_right (by omega), h, show 4^n * 4 = (4^n * 2) * 2 by omega, Nat.mul_div_cancel _ (by decide)]

theorem track (n j : Nat) (hj : j ≤ 2*n+1) :
    run (seed (n+1)) (j+1) = 2^(2*n+1-j) := by
  rw [run,(first n).2,powers _ _ hj]

theorem reaches (n : Nat) : run (seed (n+1)) (2*(n+1)) = 1 := by
  rw [show 2*(n+1) = (2*n+1)+1 by omega,track n _ (by omega)]
  simp

-- Knowing the initial parity bit and the list of required flips
-- determines all successive parity bits on a fixed one-step row.
def response (b y : Nat → Bool) (i : Nat) := (b i ^^ y i) ^^ b (i+1)

theorem recovery {b c y : Nat → Bool} (h : b 0 = c 0) (d : Nat)
    (e : ∀ i < d, response b y i = response c y i) :
    ∀ i ≤ d, b i = c i := by
  intro i hi
  induction i with
  | zero => exact h
  | succ i ih =>
    have v := e i hi
    unfold response at v
    rw [ih (by omega)] at v
    revert v
    cases c i <;> cases y i <;> cases b (i+1) <;> cases c (i+1) <;> decide

#print axioms reaches
#print axioms recovery
end Extremes
