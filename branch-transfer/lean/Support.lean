import Std

/-!
Collecting the signed support coefficients before changing the price.
A forest contains a list of children. Each node knows its incoming edge
weight, its two candidate masses and its nonnegative marginal. The central
result compares all signed expressions simultaneously. No enumeration of
supports or assumption about the arithmetic certificates is used.
-/

namespace C90.Support

structure Price where
  a : Rat
  v : Rat
  lo : Rat
  hi : Rat

inductive Forest
  | nil
  | cons (x : Price) (child rest : Forest)

open Forest

def edgeSum : Forest → Rat
  | nil => 0
  | cons x _ t => x.a + edgeSum t

def weighted (f : Price → Rat) : Forest → Rat
  | nil => 0
  | cons x _ t => x.a*f x + weighted f t

-- Each signed coefficient is multiplied by the actual marginal at the node.
def total (f : Price → Rat) : Forest → Rat
  | nil => 0
  | cons x c t =>
      ((1 + edgeSum c)*f x - weighted f c)*x.v + total f c + total f t

def legal (parent : Rat) : Forest → Prop
  | nil => True
  | cons x c t =>
      x.lo ≤ x.hi ∧ x.a*parent ≤ (1 + edgeSum c)*x.v ∧
        legal x.v c ∧ legal parent t

theorem collect (g : Forest) (v : Rat) (h : legal v g) :
    total Price.lo g - v*weighted Price.lo g ≤
    total Price.hi g - v*weighted Price.hi g := by
  induction g generalizing v with
  | nil => simp [total, weighted]
  | cons x c t ch th =>
      rcases h with ⟨hle, flow, hch, htl⟩
      have first := ch x.v hch
      have rest := th v htl
      have cross := Rat.mul_nonneg (show 0 ≤ x.hi-x.lo by grind)
        (show 0 ≤ (1+edgeSum c)*x.v-x.a*v by grind)
      simp only [total, weighted]
      grind

theorem monotone (g : Forest) (h : legal 0 g) :
    total Price.lo g ≤ total Price.hi g := by
  have k := collect g 0 h
  grind

-- At the child with new prime p, the incoming factor times (p-1)
-- equals one plus the sum over its own children.
theorem localLink (a p r u z : Rat) (ha : 0 ≤ a)
    (h : a*(p-1) = 1+r) (hv : u ≤ (p-1)*z) :
    a*u ≤ (1+r)*z := by
  have k := Rat.mul_nonneg ha (show 0 ≤ (p-1)*z-u by grind)
  rw [← h]
  grind

-- The partial product of reciprocals of miss probabilities increases
-- by exactly the next edge factor.
theorem nextProduct (pre a p : Rat) (h : a*(p-1)=pre) :
    pre + a = a*p := by grind

-- The sum of the shallow and deep densities is bounded before taking the
-- positive part at the ternary insertion. u is the unweighted shallow cap,
-- z the cap after the amplification, and s,t the respective actual values.
theorem ternaryClip (w k u z s t d r a : Rat)
    (hr : 0 ≤ r) (ha : 0 ≤ a) (ha1 : a ≤ r)
    (hd : s+d ≤ w) (hs : s ≤ u) (ht : t-s ≤ z-u)
    (hc : r*z + a*(w-u) ≤ k) :
    0 ≤ k - r*t - a*d := by
  have e := Rat.mul_nonneg ha (show 0 ≤ w-s-d by grind)
  have f := Rat.mul_nonneg (show 0 ≤ r-a by grind) (show 0 ≤ u-s by grind)
  have g := Rat.mul_nonneg hr (show 0 ≤ (z-u)-(t-s) by grind)
  grind

-- Collect the two coefficients after inserting the real ternary coordinate.
theorem pair (u v b c x y z : Rat) :
    (u-b*x)*(3*y/2) + (v-c*x)*(z-y/2) =
      ((3*u-v)/2 - (3*b-c)*x/2)*y + (v-c*x)*z := by grind

-- Upper labels may replace the real marginal only after checking the sign.
theorem replaceAfterAveraging (k a b v y : Rat) (hle : b ≤ a)
    (hcap : b ≤ k) (hv : 0 ≤ v) (hvy : v ≤ y) :
    (k-a)*v ≤ (k-b)*y := by
  have h := Rat.mul_nonneg (show 0 ≤ a-b by grind) hv
  have q := Rat.mul_nonneg (show 0 ≤ k-b by grind) (show 0 ≤ y-v by grind)
  grind

#print axioms collect
#print axioms monotone
#print axioms localLink
#print axioms nextProduct
#print axioms ternaryClip
#print axioms pair
#print axioms replaceAfterAveraging
end C90.Support
