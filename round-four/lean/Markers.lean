import Std

/-!
Local signs for MARKERS.md, and the terminal credit and load
normalization for CONTROLS.md. Prices are in rational units.
-/
namespace ErdosTwo.Markers

-- u and v are the prices off and on the newly adjoined prime.
theorem onPrice (q u v L : Rat) (h : 5 ≤ q) (hs : L ≤ u+v)
    (hp : (2*q-1)*u ≤ (q-1)^2*v) :
    (2*q-1)*L ≤ q^2*v := by
  have a := Rat.mul_nonneg (show 0 ≤ 2*q-1 by grind) (show 0 ≤ u+v-L by grind)
  grind

theorem cancel (v a : Rat) (hv : 0 < v) (ha : 0 ≤ v*a) : 0 ≤ a := by
  apply Classical.byContradiction
  intro h
  have e := Rat.mul_pos hv (show 0 < -a by grind)
  grind

theorem remaining (q v L a : Rat) (hq : 5 ≤ q)
    (allowed : a*q^2 ≤ (q+1)*L) (share : (2*q-1)*L ≤ q^2*v) :
    (2*q-1)*a ≤ (q+1)*v := by
  have x := Rat.mul_nonneg (show 0 ≤ 2*q-1 by grind)
    (show 0 ≤ (q+1)*L-a*q^2 by grind)
  have y := Rat.mul_nonneg (show 0 ≤ q+1 by grind)
    (show 0 ≤ q^2*v-(2*q-1)*L by grind)
  have p := Rat.mul_pos (show 0 < q by grind) (show 0 < q by grind)
  have t := cancel (q*q) ((q+1)*v-(2*q-1)*a) p (by grind)
  grind

theorem signs (q u v s z a : Rat) (h : 5 ≤ q) (hu : 0 ≤ u)
    (hv : 0 < v) (ha : 0 ≤ a) (hs : 0 ≤ s)
    (hp : (2*q-1)*u ≤ (q-1)^2*v)
    (hc : (2*q-1)*a ≤ (q+1)*v)
    (hr : (q-1)*s=1) (hz : z*v=s*u-a) :
    (2*q-1)*(1+z) ≥ (q-1)*(1-s) ∧
    (2*q-1)*(1-z) ≥ (q-1)*(1+s) := by
  have a₀ := Rat.mul_nonneg (show 0 ≤ 2*q-1 by grind) ha
  have a₁ := Rat.mul_nonneg hs hu
  have a₂ := Rat.mul_nonneg (show 0 ≤ 2*q-1 by grind) a₁
  have a₃ := Rat.mul_nonneg hs (show 0 ≤ (q-1)^2*v-(2*q-1)*u by grind)
  have a₄ := congrArg (fun x : Rat => x*(q-1)*v) hr
  have a₅ := congrArg (fun x : Rat => x*(2*q-1)) hz
  have x := cancel v (q-1-(2*q-1)*z) hv (by grind)
  have y := cancel v ((2*q-1)*z+q+1) hv (by grind)
  grind

theorem nextBudget (u v a m L s z : Rat) (hs : L ≤ u+v)
    (ha : 0 ≤ a) (hm : a ≤ m) (hc : z*v=s*u-a) :
    L-m ≤ (1-s)*u+(1+z)*v ∧ L-m ≤ (1+s)*u+(1-z)*v := by grind

theorem normalized (h t a c d : Rat)
    (hh : 0 ≤ h) (ht : h ≤ t) (hc : 1 ≤ c) (hd : 0 ≤ d) :
    t*max 0 (1+c*(h*a-d-1)) ≤ h*max 0 (1+c*(t*a-d-1)) := by
  have g := Rat.mul_nonneg (show 0 ≤ c by grind) hd
  have x := Rat.mul_nonneg (show 0 ≤ t-h by grind) (show 0 ≤ c+c*d-1 by grind)
  have y := Rat.mul_nonneg hh (show 0 ≤ max 0 (1+c*(t*a-d-1)) by grind)
  have z := Rat.mul_nonneg hh
    (show 0 ≤ max 0 (1+c*(t*a-d-1)) - (1+c*(t*a-d-1)) by grind)
  by_cases v : 0 ≤ 1+c*(h*a-d-1)
  · have w := congrArg (fun x : Rat => t*x)
      (show max 0 (1+c*(h*a-d-1))=1+c*(h*a-d-1) by grind)
    grind
  · grind

theorem terminal (d h r z : Rat)
    (hh : 0 ≤ h) (hr : 0 < r) (hz : r*z=1) :
    d*r+h*(1-z)+h ≤ (d+h)*r := by
  have e : 0 ≤ (r-1)*(r-1) := by
    by_cases s : 0 ≤ r-1
    · exact Rat.mul_nonneg s s
    · have t : 0 ≤ 1-r := by grind
      have a := Rat.mul_nonneg t t
      grind
  have x := cancel r (r-2+z) hr (by grind)
  have k := Rat.mul_nonneg hh x
  grind

end ErdosTwo.Markers
