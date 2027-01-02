import Std

/-!
Local rational inequalities for indivisible labels, reserve deferral,
the normalized trit demand and the redistribution on divisor pairs.
These lemmas do not assume that the covering reduction is formalized.
-/

namespace ErdosTwo.Prices

theorem atom (a q h share e : Rat)
    (held : a-h ≤ share*(q-h)+e) :
    a-share*q ≤ e+(1-share)*h := by
  grind

theorem overflow (a q h share e price : Rat)
    (hx : a-h ≤ share*(q-h)+e) (he : 0 ≤ e)
    (hc : (1-share)*price ≤ a-share*q) :
    (1-share)*max 0 (price-h) ≤ e := by
  have w := atom a q h share e hx
  by_cases hv : 0 ≤ price-h
  · have r : max 0 (price-h) = price-h := by grind
    rw [r]
    grind
  · have r : max 0 (price-h) = 0 := by grind
    rw [r]
    grind

theorem capLower (Q W L s : Rat)
    (less : L ≤ Q-W)
    (positive : 0 ≤ s) :
    s*L ≤ s*(Q-W) := by
  have u := Rat.mul_nonneg positive (show 0 ≤ Q-W-L by grind)
  grind

theorem defer (e d w y : Rat) (hd : 0 ≤ d) (h : e-d ≤ w)
    (lo : 0 ≤ y) (hi : y ≤ 1) :
    e*y + d*(1-y)^2 ≤ d + w*y := by
  have g := Rat.mul_nonneg hd (Rat.mul_nonneg lo (show 0 ≤ 1-y by grind))
  have j := Rat.mul_nonneg (show 0 ≤ w-(e-d) by grind) lo
  grind

theorem orderWindow (l u y : Rat) (hl : l ≤ y) (hu : y ≤ u) :
    y^2 ≤ (l+u)*y-l*u := by
  have j := Rat.mul_nonneg (show 0 ≤ y-l by grind) (show 0 ≤ u-y by grind)
  grind

theorem signedRate (l u y c k b : Rat)
    (hl : l ≤ y) (hu : y ≤ u) (hk : 0 ≤ k) (hb : 0 ≤ b) :
    (c-k*(l+u)-b)*y+k*l*u+b*l ≤ c*y-k*y^2 := by
  have s := orderWindow l u y hl hu
  have a := Rat.mul_nonneg hk (show 0 ≤ (l+u)*y-l*u-y^2 by grind)
  have t := Rat.mul_nonneg hb (show 0 ≤ y-l by grind)
  grind

theorem reserve (G P h H u beta extra : Rat)
    (lo : h-u ≤ H) (b : 0 ≤ beta)
    (pay : P+beta*H-extra ≤ G) :
    beta*(h-u)-extra ≤ G-P := by
  have m := Rat.mul_nonneg b (show 0 ≤ H-(h-u) by grind)
  grind

theorem tritSlope (a j z e o t s q : Rat)
    (old : a = t*q/3-j/3-z-e)
    (h : 0 ≤ e) (hs : 0 ≤ s) (ht : t ≤ 1) (hq : 0 ≤ q) :
    o ≤ q/3+s-(j/3+z+a-o) := by
  have r := Rat.mul_nonneg (show 0 ≤ 1-t by grind) hq
  grind

theorem mixSquare (a b t : Rat) (hn : 0 ≤ t) (hp : t ≤ 1) :
    ((1-t)*a+t*b)^2 ≤ (1-t)*a^2+t*b^2 := by
  have h : 0 ≤ (a-b)*(a-b) := by
    by_cases e : 0 ≤ a-b
    · exact Rat.mul_nonneg e e
    · have m : 0 ≤ b-a := by grind
      have := Rat.mul_nonneg m m
      grind
  have k := Rat.mul_nonneg (Rat.mul_nonneg hn (show 0 ≤ 1-t by grind)) h
  grind

def large (x : Rat) := min 1 (2*x)
def small (x : Rat) := max 0 (2*x-1)
theorem pair (x : Rat) (hl : 0 ≤ x) (hu : x ≤ 1) :
    0 ≤ small x ∧ small x ≤ x ∧ x ≤ large x ∧
    large x ≤ 1 ∧ small x + large x = 2*x := by
  unfold small large
  grind

theorem pairSplit (x a b : Rat) :
    large x*a + small x*b =
    (x-min x (1-x))*(a+b)+2*min x (1-x)*a := by
  unfold small large
  by_cases h : x ≤ 1-x <;> grind

-- Multiply the two hinges by p-1 before comparison.
theorem terminalPower (p z t h : Rat) (hp : 1 ≤ p)
    (eqn : (p-1)*z=p*t) :
    (p-1)*max 0 (h-t) ≤ max 0 (p*h-(p-1)*z) := by
  have L : 0 ≤ max 0 (p*h-(p-1)*z) := by grind
  have U : p*h-(p-1)*z ≤ max 0 (p*h-(p-1)*z) := by grind
  by_cases h0 : 0 ≤ h-t
  · have r : max 0 (h-t) = h-t := by grind
    rw [r]
    have m := Rat.mul_nonneg (show 0 ≤ p-1 by grind) h0
    grind
  · have r : max 0 (h-t) = 0 := by grind
    rw [r]
    grind

theorem paidDigits :
    (3:Rat)*(426407/100000000)*(29/200)*(77/50000) =
    28565004930/10000000000000000 ∧
    (674144221005658:Rat)/10000000000000000 < 6/89 ∧
    (6:Rat)/89 < 674198600543842/10000000000000000 := by
  decide +kernel

end ErdosTwo.Prices
