import Std

/-! Finite coefficient theorem and local charge of REVERSE_ORDER.md.

An atom has mass x = u_j + pi_j v_j and its second-axis part
z = pi_j v_j. The geometric factor in the proof is g = 1/(b-1).
The construction of the two nonnegative losses from cylinders is
separate from this algebraic theorem. -/
namespace C90.ReverseOrder

structure Atom where
  a : Rat
  x : Rat
  z : Rat
  pay : 0 ≤ a
  pos : 0 ≤ z
  le : z ≤ x

def weights : List Atom → Rat
  | [] => 0
  | t::ts => t.a + weights ts

def mass : List Atom → Rat
  | [] => 0
  | t::ts => t.x + mass ts

def cost (g : Rat) : List Atom → Rat
  | [] => 0
  | t::ts => max ((1+g)*t.a + weights ts) (cost g ts)

def truncated (g s : Rat) : List Atom → Rat
  | [] => 0
  | t::ts => t.a * (s + t.x + g*t.z) + truncated g (s+t.x) ts

theorem splitSum (g s : Rat) (xs : List Atom) :
    truncated g s xs = s*weights xs + truncated g 0 xs := by
  induction xs generalizing s with
  | nil => simp only [weights, truncated]; grind
  | cons t ts ih =>
    simp only [truncated,weights]
    have h := ih (s+t.x)
    have k := ih (0+t.x)
    grind

theorem nonnegMass (xs : List Atom) : 0 ≤ mass xs := by
  induction xs with
  | nil => exact Rat.le_refl
  | cons t ts ih =>
    have hp := t.pos
    have hl := t.le
    rw [mass]
    grind

theorem allCutoffs (g : Rat) (xs : List Atom) (hg : 0 ≤ g) :
    truncated g 0 xs ≤ cost g xs * mass xs := by
  induction xs with
  | nil => simp [truncated,cost,mass]
  | cons t ts ih =>
    have hp := t.pos
    have hl := t.le
    let c := (1+g)*t.a+weights ts
    have hm : c ≤ cost g (t::ts) := by
      unfold c
      rw [cost, Rat.max_def]
      split <;> grind
    have hk : cost g ts ≤ cost g (t::ts) := by
      rw [cost, Rat.max_def]
      split <;> grind
    have a := Rat.mul_nonneg (show 0 ≤ cost g (t::ts)-c by grind)
      (show 0 ≤ t.x by grind)
    have b := Rat.mul_nonneg (show 0 ≤ cost g (t::ts)-cost g ts by grind)
      (nonnegMass ts)
    have d := Rat.mul_nonneg (Rat.mul_nonneg hg t.pay)
      (show 0 ≤ t.x-t.z by grind)
    have h := splitSum g (0+t.x) ts
    rw [truncated,mass]
    unfold c at a
    grind

-- A single active second-axis loss forces its displayed coefficient.
theorem singleLevel (g weight tail x : Rat) :
    weight*(x+g*x)+tail*x = ((1+g)*weight+tail)*x := by grind

theorem twoDigits (v w : Rat) (hv : 0 ≤ v) :
    max (2*v+4*w) (max (4*v+4*w) (max (8*w) 0)) =
      max (4*v+4*w) (max (8*w) 0) := by
  simp only [Rat.max_def]
  grind

theorem localCharge (a b raw full remainder used admitted : Rat)
    (hb : 2*a ≤ b) (hp : 0 ≤ remainder)
    (hs : full-raw ≤ 2*remainder) (hu : 0 ≤ used)
    (hx : used ≤ a) (h : admitted ≤ used*full) :
    admitted ≤ used*raw + b*remainder := by
  have h1 := Rat.mul_nonneg hu (show 0 ≤ 2*remainder-(full-raw) by grind)
  have h2 := Rat.mul_nonneg (show 0 ≤ b-2*used by grind) hp
  grind

#print axioms splitSum
#print axioms nonnegMass
#print axioms allCutoffs
#print axioms singleLevel
#print axioms twoDigits
#print axioms localCharge
end C90.ReverseOrder
