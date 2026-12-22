import Std

namespace Excursion

-- Every step has 2^v * y = 3*x+1 with v >= 1 + d*g.
-- n counts edges, G counts all hidden groups, m is a common lower bound.
inductive Path (m d : Nat) : Nat → Nat → Nat → Nat → Prop where
  | nil (x : Nat) (h : m ≤ x) : Path m d x x 0 0
  | step {x y z n G v g : Nat} (hx : m ≤ x)
      (eq : 2^v * y = 3*x+1) (hv : d*g+1 ≤ v)
      (rest : Path m d y z n G) : Path m d x z (n+1) (G+g)

theorem first {m d x y n G : Nat} (p : Path m d x y n G) : m ≤ x := by
  cases p with
  | nil _ h => exact h
  | step h _ _ _ => exact h

private theorem one {m d x y v g : Nat} (hy : m ≤ y)
    (eq : 2^v * y = 3*x+1) (hv : d*g+1 ≤ v) :
    2*((2^d*m)^g)*(y+1) ≤ 3*((m+1)^g)*(x+1) := by
  have h := Nat.mul_le_mul_right y (Nat.pow_le_pow_right (by decide : 2 > 0) hv)
  rw [eq, Nat.pow_succ, Nat.pow_mul] at h
  cases g with
  | zero =>
    simp only [Nat.pow_zero, Nat.mul_one, Nat.one_mul] at *
    omega
  | succ r =>
    have h₁ : m*(y+1) ≤ (m+1)*y := by rw [Nat.mul_add, Nat.add_mul]; omega
    have h₂ : m^(r+1)*(y+1) ≤ (m+1)^(r+1)*y := by
      rw [Nat.pow_succ, Nat.pow_succ, Nat.mul_assoc, Nat.mul_assoc]
      exact Nat.mul_le_mul (Nat.pow_le_pow_left (by omega) r) h₁
    rw [Nat.mul_pow]
    calc
      _ = 2*(2^d)^(r+1)*(m^(r+1)*(y+1)) := by ac_rfl
      _ ≤ 2*(2^d)^(r+1)*((m+1)^(r+1)*y) := Nat.mul_le_mul_left _ h₂
      _ = (m+1)^(r+1)*((2^d)^(r+1)*2*y) := by ac_rfl
      _ ≤ (m+1)^(r+1)*(3*(x+1)) := Nat.mul_le_mul_left _ (by omega)
      _ = _ := by ac_rfl

theorem product_bound {m d x y n G : Nat} (p : Path m d x y n G) :
    2^n*(2^d*m)^G*(y+1) ≤ 3^n*(m+1)^G*(x+1) := by
  induction p with
  | nil => simp
  | @step x y z n G v g hx eq hv rest ih =>
    have h := one (first rest) eq hv
    rw [Nat.pow_succ, Nat.pow_succ, Nat.pow_add, Nat.pow_add]
    calc
      _ = (2*(2^d*m)^g)*(2^n*(2^d*m)^G*(z+1)) := by ac_rfl
      _ ≤ (2*(2^d*m)^g)*(3^n*(m+1)^G*(y+1)) := Nat.mul_le_mul_left _ ih
      _ = (3^n*(m+1)^G)*(2*(2^d*m)^g*(y+1)) := by ac_rfl
      _ ≤ (3^n*(m+1)^G)*(3*(m+1)^g*(x+1)) := Nat.mul_le_mul_left _ h
      _ = _ := by ac_rfl

private theorem powers {m U V G : Nat} (hm : 3 ≤ m) (hg : 0 < G)
    (h : 4*m*U < 3*(m+1)*V) : 4*m*U^G < 3*(m+1)*V^G := by
  have huv : U < V := Nat.lt_of_mul_lt_mul_left
    (Nat.lt_of_lt_of_le h (Nat.mul_le_mul_right V (by omega : 3*(m+1) ≤ 4*m)))
  cases G with
  | zero => omega
  | succ r =>
    have h₁ := Nat.mul_le_mul_left (4*m*U) (Nat.pow_le_pow_left (Nat.le_of_lt huv) r)
    have h₂ := Nat.mul_lt_mul_of_pos_right h (Nat.pow_pos
      (show 0 < V by omega) : 0 < V^r)
    rw [Nat.pow_succ, Nat.pow_succ]
    calc
      _ = 4*m*U*U^r := by ac_rfl
      _ < 3*(m+1)*V*V^r := Nat.lt_of_le_of_lt h₁ h₂
      _ = _ := by ac_rfl

private theorem clock {n t : Nat} (h : n < t) :
    3*2^t*3^n ≤ 2*2^n*3^t := by
  obtain ⟨s, hs⟩ := Nat.exists_eq_add_of_le (show n+1 ≤ t from h)
  rw [hs, Nat.pow_add 2 (n+1) s, Nat.pow_add 3 (n+1) s, Nat.pow_succ, Nat.pow_succ]
  calc
    _ = (3*2^n*2*3^n)*2^s := by ac_rfl
    _ ≤ (3*2^n*2*3^n)*3^s := Nat.mul_le_mul_left _ (Nat.pow_le_pow_left (by decide) s)
    _ = _ := by ac_rfl

-- q=K+1. The hypothesis is the integer test 2*3^K < 2^d*2^K.
theorem excursion_bound {m d x y n G q : Nat}
    (p : Path m d x y n G) (hm : 3 ≤ m) (hx : x < 2*m)
    (hy : m ≤ y) (hg : 0 < G) (hq : 4*3^q < 3*2^q*2^d) :
    q*G ≤ n := by
  have h₀ : 4*m*(3^q*(m+1)) < 3*(m+1)*(2^q*(2^d*m)) := by
    calc
      _ = 4*3^q*(m*(m+1)) := by ac_rfl
      _ < 3*2^q*2^d*(m*(m+1)) :=
        Nat.mul_lt_mul_of_pos_right hq (Nat.mul_pos (by omega) (by omega))
      _ = _ := by ac_rfl
  have h := powers hm hg h₀
  rw [Nat.mul_pow, Nat.mul_pow (2^q), ← Nat.pow_mul, ← Nat.pow_mul] at h
  have h₁ : 2^n*(2^d*m)^G*(m+1) ≤ 3^n*(m+1)^G*(2*m) :=
    Nat.le_trans (Nat.mul_le_mul_left _ (by omega : m+1 ≤ y+1))
      (Nat.le_trans (product_bound p) (Nat.mul_le_mul_left _ hx))
  apply Nat.le_of_not_gt
  intro bad
  apply Nat.not_le_of_lt (Nat.mul_lt_mul_of_pos_left h (Nat.pow_pos (by decide : 0 < 2) :
    0 < 2^n))
  calc
    _ = (3*2^(q*G))*(2^n*(2^d*m)^G*(m+1)) := by ac_rfl
    _ ≤ (3*2^(q*G))*(3^n*(m+1)^G*(2*m)) := Nat.mul_le_mul_left _ h₁
    _ = (3*2^(q*G)*3^n)*((m+1)^G*(2*m)) := by ac_rfl
    _ ≤ (2*2^n*3^(q*G))*((m+1)^G*(2*m)) := Nat.mul_le_mul_right _ (clock bad)
    _ = _ := by rw [show (4 : Nat) = 2*2 by decide]; ac_rfl

theorem mod18 {m x y n G : Nat} (p : Path m 6 x y n G) (hm : 3 ≤ m)
    (hx : x < 2*m) (hy : m ≤ y) (hg : 0 < G) : 9*G ≤ n :=
  excursion_bound p hm hx hy hg (by decide)

-- Explicit infinite family meeting the bound, eight intermediate entries high.
def base (t : Nat) := 3383 + 39366*t
def start (t : Nat) := 5631 + 65536*t

theorem sharp_path (t : Nat) : Path (base t) 6 (start t) (base t) 9 1 := by
  unfold start base
  refine Path.step (v := 1) (g := 0) (n := 8) (G := 1) (y := 8447+98304*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 7) (G := 1) (y := 12671+147456*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 6) (G := 1) (y := 19007+221184*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 5) (G := 1) (y := 28511+331776*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 4) (G := 1) (y := 42767+497664*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 3) (G := 1) (y := 64151+746496*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 2) (G := 1) (y := 96227+1119744*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 1) (g := 0) (n := 1) (G := 1) (y := 144341+1679616*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  refine Path.step (v := 7) (g := 1) (n := 0) (G := 0) (y := 3383+39366*t) ?_ ?_ (by decide) ?_
  · omega
  · simp [Nat.pow_succ]; omega
  exact Path.nil _ (Nat.le_refl _)

theorem sharp_band (t : Nat) :
    3 ≤ base t ∧ base t ≤ start t ∧ start t < 2*base t ∧
    2*base t ≤ 8447+98304*t ∧ 2*base t ≤ 12671+147456*t ∧
    2*base t ≤ 19007+221184*t ∧ 2*base t ≤ 28511+331776*t ∧
    2*base t ≤ 42767+497664*t ∧ 2*base t ≤ 64151+746496*t ∧
    2*base t ≤ 96227+1119744*t ∧ 2*base t ≤ 144341+1679616*t := by
  unfold base start
  omega

theorem sharp_steps (t : Nat) :
    (5631+65536*t) % 2 = 1 ∧ 3*(5631+65536*t)+1 = 2*(8447+98304*t) ∧
    (8447+98304*t) % 2 = 1 ∧ 3*(8447+98304*t)+1 = 2*(12671+147456*t) ∧
    (12671+147456*t) % 2 = 1 ∧ 3*(12671+147456*t)+1 = 2*(19007+221184*t) ∧
    (19007+221184*t) % 2 = 1 ∧ 3*(19007+221184*t)+1 = 2*(28511+331776*t) ∧
    (28511+331776*t) % 2 = 1 ∧ 3*(28511+331776*t)+1 = 2*(42767+497664*t) ∧
    (42767+497664*t) % 2 = 1 ∧ 3*(42767+497664*t)+1 = 2*(64151+746496*t) ∧
    (64151+746496*t) % 2 = 1 ∧ 3*(64151+746496*t)+1 = 2*(96227+1119744*t) ∧
    (96227+1119744*t) % 2 = 1 ∧ 3*(96227+1119744*t)+1 = 2*(144341+1679616*t) ∧
    (144341+1679616*t) % 2 = 1 ∧ 3*(144341+1679616*t)+1 = 128*(3383+39366*t) ∧
    base t % 2 = 1 := by
  unfold base
  omega

#print axioms sharp_steps
#print axioms sharp_path
#print axioms sharp_band
#print axioms excursion_bound
#print axioms mod18
end Excursion
