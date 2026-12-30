import Std

/-!
The unrestricted inequality in MEMORY.md. The actual second-digit product is
zero when the two parents differ. We first compare the two products at a
right word with products gated by one common reference pair of parities.
The extremal count of different signs on the left is then a split of a list.
-/

namespace C90.Wide

def agree (a b : Bool) : Int := if a=b then 1 else 0
def differs (a b : Bool) : Int := if a=b then 0 else 1
def sign (a : Bool) : Int := if a then 1 else -1

def signed (p q a b : Bool) : Int := agree p q * sign a * sign b

theorem oneEdge :
    ∀ p q z p₀ z₀ a b y : Bool,
    signed p z a y - signed q z b y ≤
      2*agree p₀ z₀*differs a b +
      differs p p₀ + differs q p₀ + 2*differs z z₀ := by
  decide

def pop (b : Bool) : List Bool → Int
  | [] => 0
  | t::ts => agree b t + pop b ts

def crossing : List Bool → Int
  | [] => 0
  | t::ts => pop (!t) ts + crossing ts

theorem total (xs : List Bool) :
    pop true xs + pop false xs = (xs.length : Int) := by
  induction xs with
  | nil => simp [pop]
  | cons b t ih =>
      cases b <;> simp [pop, agree] <;> omega

theorem pairs (xs : List Bool) :
    crossing xs = pop true xs * pop false xs := by
  induction xs with
  | nil => simp [crossing,pop]
  | cons b t ih =>
      cases b <;> simp [crossing,pop,agree] <;> grind

theorem cut (xs : List Bool) :
    2*crossing xs ≤ (xs.length : Int)^2 / 2 := by
  rw [pairs, ← total]
  have sq : 0 ≤ (pop true xs-pop false xs)*(pop true xs-pop false xs) := by
    by_cases h : 0 ≤ pop true xs-pop false xs
    · exact Int.mul_nonneg h h
    · have w : 0 ≤ pop false xs-pop true xs := by omega
      have z := Int.mul_nonneg w w
      grind
  have h : 4*(pop true xs*pop false xs) ≤ (pop true xs+pop false xs)^2 := by
    grind
  omega

#print axioms oneEdge
#print axioms total
#print axioms pairs
#print axioms cut
end C90.Wide
