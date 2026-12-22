import Std

namespace Companion

def step (x : Nat) : Nat := if x % 2 = 0 then x/2 else (3*x+1)/2

def run : Nat → Nat → Nat
  | 0, x => x
  | t+1, x => step (run t x)

def Good (x : Nat) : Prop := ∃ t, run t x = 1

def Allowed (x : Nat) : Prop := x%2048 = 303 ∨ x%2048 = 1071

def Follows (x : Nat) : Prop := ∀ j, Allowed (run (11*j) x)

theorem plus (t j x : Nat) : run (t+j) x = run j (run t x) := by
  induction j with
  | zero => rfl
  | succ j ih => rw [← Nat.add_assoc, run, ih, run]

theorem small (t x : Nat) (h : x = 1 ∨ x = 2) :
    run t x = 1 ∨ run t x = 2 := by
  induction t with
  | zero => exact h
  | succ t ih =>
    rw [run]
    rcases ih with e|e <;> rw [e] <;> decide

theorem block303 (k : Nat) : run 11 (2048*k+303) = 2187*k+325 := by
  have h0 : step (2048*k+303) = 3072*k+455 := by unfold step; split <;> omega
  have h1 : step (3072*k+455) = 4608*k+683 := by unfold step; split <;> omega
  have h2 : step (4608*k+683) = 6912*k+1025 := by unfold step; split <;> omega
  have h3 : step (6912*k+1025) = 10368*k+1538 := by unfold step; split <;> omega
  have h4 : step (10368*k+1538) = 5184*k+769 := by unfold step; split <;> omega
  have h5 : step (5184*k+769) = 7776*k+1154 := by unfold step; split <;> omega
  have h6 : step (7776*k+1154) = 3888*k+577 := by unfold step; split <;> omega
  have h7 : step (3888*k+577) = 5832*k+866 := by unfold step; split <;> omega
  have h8 : step (5832*k+866) = 2916*k+433 := by unfold step; split <;> omega
  have h9 : step (2916*k+433) = 4374*k+650 := by unfold step; split <;> omega
  have h10 : step (4374*k+650) = 2187*k+325 := by unfold step; split <;> omega
  simp only [run, h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]

theorem block297 (k : Nat) : run 11 (2048*k+297) = 2187*k+319 := by
  have h0 : step (2048*k+297) = 3072*k+446 := by unfold step; split <;> omega
  have h1 : step (3072*k+446) = 1536*k+223 := by unfold step; split <;> omega
  have h2 : step (1536*k+223) = 2304*k+335 := by unfold step; split <;> omega
  have h3 : step (2304*k+335) = 3456*k+503 := by unfold step; split <;> omega
  have h4 : step (3456*k+503) = 5184*k+755 := by unfold step; split <;> omega
  have h5 : step (5184*k+755) = 7776*k+1133 := by unfold step; split <;> omega
  have h6 : step (7776*k+1133) = 11664*k+1700 := by unfold step; split <;> omega
  have h7 : step (11664*k+1700) = 5832*k+850 := by unfold step; split <;> omega
  have h8 : step (5832*k+850) = 2916*k+425 := by unfold step; split <;> omega
  have h9 : step (2916*k+425) = 4374*k+638 := by unfold step; split <;> omega
  have h10 : step (4374*k+638) = 2187*k+319 := by unfold step; split <;> omega
  simp only [run, h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]

theorem block1071 (k : Nat) : run 11 (2048*k+1071) = 2187*k+1145 := by
  have h0 : step (2048*k+1071) = 3072*k+1607 := by unfold step; split <;> omega
  have h1 : step (3072*k+1607) = 4608*k+2411 := by unfold step; split <;> omega
  have h2 : step (4608*k+2411) = 6912*k+3617 := by unfold step; split <;> omega
  have h3 : step (6912*k+3617) = 10368*k+5426 := by unfold step; split <;> omega
  have h4 : step (10368*k+5426) = 5184*k+2713 := by unfold step; split <;> omega
  have h5 : step (5184*k+2713) = 7776*k+4070 := by unfold step; split <;> omega
  have h6 : step (7776*k+4070) = 3888*k+2035 := by unfold step; split <;> omega
  have h7 : step (3888*k+2035) = 5832*k+3053 := by unfold step; split <;> omega
  have h8 : step (5832*k+3053) = 8748*k+4580 := by unfold step; split <;> omega
  have h9 : step (8748*k+4580) = 4374*k+2290 := by unfold step; split <;> omega
  have h10 : step (4374*k+2290) = 2187*k+1145 := by unfold step; split <;> omega
  simp only [run, h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]

theorem block1065 (k : Nat) : run 11 (2048*k+1065) = 2187*k+1139 := by
  have h0 : step (2048*k+1065) = 3072*k+1598 := by unfold step; split <;> omega
  have h1 : step (3072*k+1598) = 1536*k+799 := by unfold step; split <;> omega
  have h2 : step (1536*k+799) = 2304*k+1199 := by unfold step; split <;> omega
  have h3 : step (2304*k+1199) = 3456*k+1799 := by unfold step; split <;> omega
  have h4 : step (3456*k+1799) = 5184*k+2699 := by unfold step; split <;> omega
  have h5 : step (5184*k+2699) = 7776*k+4049 := by unfold step; split <;> omega
  have h6 : step (7776*k+4049) = 11664*k+6074 := by unfold step; split <;> omega
  have h7 : step (11664*k+6074) = 5832*k+3037 := by unfold step; split <;> omega
  have h8 : step (5832*k+3037) = 8748*k+4556 := by unfold step; split <;> omega
  have h9 : step (8748*k+4556) = 4374*k+2278 := by unfold step; split <;> omega
  have h10 : step (4374*k+2278) = 2187*k+1139 := by unfold step; split <;> omega
  simp only [run, h0, h1, h2, h3, h4, h5, h6, h7, h8, h9, h10]

theorem transfer (x : Nat) (h : Allowed x) : run 11 (x-6) + 6 = run 11 x := by
  obtain ⟨k, hk⟩ : ∃ k, x = 2048*k+303 ∨ x = 2048*k+1071 := by
    refine ⟨x/2048, ?_⟩
    unfold Allowed at h
    omega
  rcases hk with rfl|rfl
  · rw [show 2048*k+303-6 = 2048*k+297 by omega, block297, block303]
  · rw [show 2048*k+1071-6 = 2048*k+1065 by omega, block1065, block1071]

theorem all_blocks (x : Nat) (h : Follows x) (j : Nat) :
    run (11*j) (x-6) + 6 = run (11*j) x := by
  induction j with
  | zero =>
    have e := h 0
    simp [Allowed, run] at e
    simp only [run]
    omega
  | succ j ih =>
    rw [Nat.mul_succ, plus, plus (11*j) 11 x]
    have he : run (11*j) (x-6) = run (11*j) x - 6 := by omega
    rw [he]
    exact transfer _ (h j)

theorem smaller_bad (x : Nat) (h : Follows x) : 0 < x-6 ∧ ¬ Good (x-6) := by
  have e := h 0
  simp [Allowed, run] at e
  refine ⟨by omega, ?_⟩
  rintro ⟨t, ht⟩
  have hs : run (11*t) (x-6) = 1 ∨ run (11*t) (x-6) = 2 := by
    rw [show 11*t = t+10*t by omega, plus, ht]
    exact small _ _ (Or.inl rfl)
  have he := all_blocks x h t
  have hm := h t
  unfold Allowed at hm
  omega

theorem not_least (x : Nat) (h : Follows x)
    (hmin : ∀ y, 0 < y → y < x → Good y) : False := by
  obtain ⟨hy,hbad⟩ := smaller_bad x h
  exact hbad (hmin (x-6) hy (by omega))

#print axioms not_least
end Companion
