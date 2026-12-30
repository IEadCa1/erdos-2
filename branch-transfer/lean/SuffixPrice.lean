import Std

/-!
Local rational inequalities in SUFFIX_INTERPOLATION.md.  The equations
defining d are cleared of the positive denominator 1-b.
-/
namespace C90.SuffixPrice

def interpolation (u b r d : Rat) : Prop :=
  (1-b)*d = u*b + (1-u-b)*r

theorem original (u b r d : Rat) (eq : interpolation u b r d) :
    (1-b)*(d-b) = (1-u-b)*(r-b) ∧
    (1-b)*(1-u-d) = (1-u-b)*(1-r) := by
  unfold interpolation at eq
  grind

theorem cancel (b x : Rat) (lt : b < 1) (h : 0 ≤ (1-b)*x) : 0 ≤ x := by
  by_cases hx : 0 ≤ x
  · exact hx
  · have := Rat.mul_pos (show 0 < 1-b by grind) (show 0 < -x by grind)
    grind

theorem guard (u b r d m : Rat) (eq : interpolation u b r d)
    (hp : 0 ≤ u) (hb : 0 ≤ b) (hu : u+b ≤ 1)
    (bm : b ≤ m) (rm : r ≤ m) (hr : 0 ≤ r) (ml : m < 1) :
    0 ≤ d ∧ u+d ≤ 1 ∧ d ≤ m*(1-u)+(1-m)*b := by
  have lt : b < 1 := by grind
  have slack : 0 ≤ 1-u-b := by grind
  have := Rat.mul_nonneg hp hb
  have := Rat.mul_nonneg slack hr
  have := Rat.mul_nonneg slack (show 0 ≤ 1-r by grind)
  have := Rat.mul_nonneg hb (show 0 ≤ 1-m by grind)
  have := Rat.mul_nonneg slack (show 0 ≤ m*(1-b)-(r-b) by grind)
  have form := original u b r d eq
  unfold interpolation at eq
  have h₁ := cancel b d lt (by grind)
  have h₂ := cancel b (1-u-d) lt (by grind)
  have h₃ := cancel b (m*(1-u)+(1-m)*b-d) lt (by grind)
  grind

theorem mean (u b r s d e p : Rat)
    (h₁ : interpolation u b r d) (h₂ : interpolation u b s e)
    (h : p*r+(1-p)*s=b) (hb : b < 1) : p*d+(1-p)*e=b := by
  unfold interpolation at h₁ h₂
  have id : (1-b)*(p*d+(1-p)*e-b)=0 := by
    have x := congrArg (fun t => p*t) h₁
    have y := congrArg (fun t => (1-p)*t) h₂
    have z := congrArg (fun t => (1-u-b)*t) h
    grind
  have a := cancel b (p*d+(1-p)*e-b) hb (by grind)
  have c := cancel b (b-(p*d+(1-p)*e)) hb (by grind)
  grind

theorem deletion (u v b c r s d e m : Rat)
    (h₁ : interpolation u b r d) (h₂ : interpolation v c s e)
    (hc : 0 ≤ c) (cb : c ≤ b) (bm : b ≤ m) (h : m < 1)
    (hv : 0 ≤ v) (vu : v ≤ u) (ub : u+b ≤ 1)
    (sr : s ≤ r) (rm : r ≤ m) :
    e-d ≤ m*(u-v) := by
  have bc : b < 1 := by grind
  have cc : c < 1 := by grind
  have a := Rat.mul_nonneg (show 0 ≤ b by grind) (show 0 ≤ 1-m by grind)
  have A := Rat.mul_nonneg
    (Rat.mul_nonneg (show 0 ≤ 1-c by grind) (show 0 ≤ u-v by grind))
    (show 0 ≤ m*(1-b)-(r-b) by grind)
  have B := Rat.mul_nonneg (Rat.mul_nonneg hv (show 0 ≤ b-c by grind)) (show 0 ≤ 1-r by grind)
  have C := Rat.mul_nonneg
    (Rat.mul_nonneg (show 0 ≤ 1-b by grind) (show 0 ≤ 1-v-c by grind))
    (show 0 ≤ r-s by grind)
  unfold interpolation at h₁ h₂
  have x := congrArg (fun t => (1-c)*t) h₁
  have y := congrArg (fun t => (1-b)*t) h₂
  have bound : 0 ≤ (1-b)*((1-c)*(m*(u-v)-e+d)) := by grind
  have := cancel c _ cc (cancel b _ bc bound)
  grind

theorem shares (m σ : Rat) (h : σ ≤ 1) :
    σ*(1-m) ≤ 1-σ*m := by grind

theorem limit (m b K : Rat) (h : m-b ≤ K*(1-b)) :
    m-K ≤ b*(1-K) := by grind

#print axioms original
#print axioms guard
#print axioms mean
#print axioms deletion
#print axioms shares
#print axioms limit

end C90.SuffixPrice
