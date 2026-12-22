import Std

namespace Slice

-- q is the multiplier 2^s. The identity holds for arbitrary integers q.
def f (q x : Int) := (q - 3)*x - 1

theorem transport (q x y : Int) (h : q*y = 3*x+1) :
    q*f q y = 3*f q x := by
  unfold f
  grind

theorem switch (q r x : Int) :
    (q-3)*f r x - (r-3)*f q x = r-q := by
  unfold f
  grind

-- Unrolled block Q*y=P*x+R and two arbitrary affine forms.
def det (a b c d P R Q : Int) : Int := a*(c*R+d*Q)-b*c*P

theorem eliminate (a b c d P R Q x y : Int) (h : Q*y=P*x+R) :
    det a b c d P R Q = a*Q*(c*y+d)-c*P*(a*x+b) := by
  unfold det
  grind

theorem common_divisor (a b c d P R Q x y g : Int) (h : Q*y=P*x+R)
    (hx : g ∣ a*x+b) (hy : g ∣ c*y+d) : g ∣ det a b c d P R Q := by
  rw [eliminate a b c d P R Q x y h]
  exact Int.dvd_sub (Int.dvd_mul_of_dvd_right hy) (Int.dvd_mul_of_dvd_right hx)

theorem append_step (P R Q x y z q : Int) (h : Q*y=P*x+R) (h' : q*z=3*y+1) :
    (q*Q)*z=(3*P)*x+(3*R+Q) := by
  grind

-- Encode only coordinates with D_i<C_i. D is monotone.
def encode : List Nat → List Nat → List Nat
  | c::cs,d::ds => if d<c then d::encode cs ds else encode cs ds
  | _,_ => []

def decode : List Nat → List Nat → List Nat
  | [],_ => []
  | c::cs,[] => c::decode cs []
  | c::cs,d::ds => if d<c then d::decode cs ds else c::decode cs (d::ds)

theorem encode_ge (cs ds : List Nat) (b : Nat) (h : ∀ d ∈ ds, b ≤ d) :
    ∀ d ∈ encode cs ds, b ≤ d := by
  induction cs generalizing ds with
  | nil => simp [encode]
  | cons c cs ih =>
    cases ds with
    | nil => simp [encode]
    | cons d ds =>
      have ht := ih ds (fun x hx => h x (List.mem_cons_of_mem d hx))
      rw [encode]
      split
      · simp only [List.mem_cons]
        rintro x (rfl|hx)
        · exact h _ (by simp)
        · exact ht x hx
      · exact ht

inductive Bounded : List Nat → List Nat → Prop where
  | nil : Bounded [] []
  | cons {c d : Nat} {cs ds : List Nat} : d ≤ c → Bounded cs ds → Bounded (c::cs) (d::ds)

theorem decode_encode (cs ds : List Nat) (hm : ds.Pairwise (· ≤ ·))
    (h : Bounded cs ds) : decode cs (encode cs ds) = ds := by
  induction h with
  | nil => rfl
  | @cons c d cs ds h ht ih =>
    have hp := List.pairwise_cons.mp hm
    have ih' := ih hp.2
    rw [encode]
    split
    next hlt => simp [decode,hlt,ih']
    next hge =>
      have he : d = c := by omega
      subst c
      have hb := encode_ge cs ds d hp.1
      cases hx : encode cs ds with
      | nil => rw [hx] at ih'; simp [decode,ih']
      | cons v vs =>
        have hd := hb v (by rw [hx]; simp)
        rw [hx] at ih'
        simp [decode,Nat.not_lt.mpr hd,ih']

-- Distinct endpoints on a lattice of step 2*P cannot both fit in the low band.
theorem spacing (m P x y r : Int) (hm : m ≤ 2*P)
    (hx : m ≤ x) (hy : y < 2*m) (hr : 1 ≤ r) (h : y-x = 2*P*r)
    (hp : 0 ≤ P) : False := by
  have hpr : 2*P*1 ≤ 2*P*r := Int.mul_le_mul_of_nonneg_left hr (by omega)
  omega

-- u is 2^(d*g+1), q is 2^v. A hidden jump pays a correction m+1 over m.
theorem shifted (q u x y m : Int) (hy : q*y = 3*x+1) (hu : 0 ≤ u)
    (hq : u ≤ q) (hm : 0 < m) (hmy : m ≤ y) :
    u*m*(y+1) ≤ 3*(x+1)*(m+1) := by
  have h₁ : m*(y+1) ≤ y*(m+1) := by grind
  have h₂ := Int.mul_le_mul_of_nonneg_left h₁ hu
  have h₃ := Int.mul_le_mul_of_nonneg_right hq (show 0 ≤ y by omega)
  have h₄ := Int.mul_le_mul_of_nonneg_right h₃ (show 0 ≤ m+1 by omega)
  have h₅ : q*y*(m+1) = (3*x+1)*(m+1) := by rw [hy]
  grind

theorem plain_step (q x y : Int) (hy : q*y = 3*x+1) (hq : 2 ≤ q)
    (h : 0 ≤ y) : 2*(y+1) ≤ 3*(x+1) := by
  have := Int.mul_le_mul_of_nonneg_right hq h
  omega

-- h high dates between two lows, g groups of d invisible divisions.
theorem hidden_cost (d K g h : Nat)
    (hk : 585*K ≤ 1000*(d-1))
    (hd : 2 ≤ d)
    (hh : 1000*d*g < 585*(h+1)+1000) : K*g ≤ h := by
  have hk' : 585*K + 1000 ≤ 1000*d := by omega
  have hi := Nat.mul_le_mul_right g hk'
  rw [Nat.add_mul, Nat.mul_assoc 585 K] at hi
  by_cases hz : g = 0
  · simp [hz]
  by_cases ho : g = 1
  · subst g
    simp only [Nat.mul_one] at *
    omega
  omega

#print axioms transport
#print axioms switch
#print axioms append_step
#print axioms plain_step
#print axioms shifted
#print axioms spacing
#print axioms hidden_cost
#print axioms common_divisor
#print axioms decode_encode
end Slice
