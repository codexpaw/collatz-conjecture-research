import Std

namespace Digits

def step (x : Nat) := if x%2=0 then x/2 else (3*x+1)/2
def run (x : Nat) : Nat → Nat
  | 0 => x
  | i+1 => step (run x i)

theorem translate (x d : Nat) :
    step (x+2*d) = step x + (if x%2=0 then 1 else 3)*d := by
  unfold step
  split <;> split <;> omega

-- At any cylinder the two children have opposite departure symbols.
theorem carry (i x : Nat) :
    ∃ a : Nat, a%2=1 ∧ ∀ d, run (x+2^i*d) i = run x i + a*d := by
  induction i with
  | zero =>
    refine ⟨1,by decide,?_⟩
    intro d
    simp [run]
  | succ i ih =>
    obtain ⟨a,ha,h⟩ := ih
    let b := if run x i%2=0 then 1 else 3
    refine ⟨b*a,?_,?_⟩
    · unfold b
      split <;> omega
    intro d
    rw [Nat.pow_succ, Nat.mul_assoc, run, h, run,
        Nat.mul_left_comm a 2 d, translate, Nat.mul_assoc b a d]

theorem flip (i x : Nat) :
    run (x+2^i) i %2 + run x i %2 = 1 := by
  obtain ⟨a,ha,h⟩ := carry i x
  have e := h 1
  simp only [Nat.mul_one] at e
  rw [e]
  omega

def mix (x y : Nat) := x+y+2*x*y

theorem left_shift (i x y : Nat) : mix (x+2^i) y = mix x y + 2^i*(1+2*y) := by
  unfold mix
  simp only [Nat.mul_add,Nat.add_mul,Nat.mul_one]
  rw [Nat.mul_left_comm (2^i) 2 y, ← Nat.mul_assoc 2 (2^i) y]
  omega

theorem right_shift (i x y : Nat) : mix x (y+2^i) = mix x y + 2^i*(1+2*x) := by
  have comm (s t : Nat) : mix s t = mix t s := by
    unfold mix
    rw [Nat.add_comm s t, Nat.mul_assoc, Nat.mul_comm s t, ← Nat.mul_assoc]
  rw [comm, left_shift, comm]

-- Balanced odd parameters also cover a carry depending on both prefixes.
theorem toggles (b u v z : Nat) :
    ((z+b*(1+2*u))%2 = (z+b)%2) ∧
    ((z+b*(1+2*v))%2 = (z+b)%2) := by
  simp only [Nat.mul_add, Nat.mul_one, Nat.mul_left_comm b 2]
  omega

-- Integer cardinality step for distinct ordered differences.
theorem energy (m n : Nat) (h : m≤n) :
    m*n + n*(n-1) ≤ 2*n*n := by
  have h₁ := Nat.mul_le_mul_right n h
  have h₂ := Nat.mul_le_mul_left n (Nat.sub_le n 1)
  rw [Nat.mul_assoc]
  omega

#print axioms carry
#print axioms flip
#print axioms left_shift
#print axioms right_shift
#print axioms toggles
#print axioms energy
end Digits
