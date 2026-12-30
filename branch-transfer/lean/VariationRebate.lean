import Std

/-!
Local ingredients of the signed-variation credit in the reserve test.
No assumption of independence among different group deficiencies.
-/
namespace C90.VariationRebate

theorem shrink (a b R h k : Rat)
    (ha : 0 ≤ a) (hb : a + k * h ≤ R)
    (dom : h*h ≤ b) :
    3/16*a*a + 3/8*R*k*h - 3/16*k*k*b ≤ 3/16*R*R := by
  have p := Rat.mul_nonneg (show 0 ≤ R-k*h-a by grind) (show 0 ≤ R-k*h+a by grind)
  have s : 0 ≤ k*k := by
    by_cases h0 : 0 ≤ k
    · exact Rat.mul_nonneg h0 h0
    · have := Rat.mul_nonneg (show 0 ≤ -k by grind) (show 0 ≤ -k by grind)
      grind
  have q := Rat.mul_nonneg s (show 0 ≤ b-h*h by grind)
  grind

def weight (l : List (Rat × Rat)) : Rat := (l.map Prod.fst).sum
def total (l : List (Rat × Rat)) : Rat := (l.map fun (x,y) => x*y).sum
def second (l : List (Rat × Rat)) : Rat := (l.map fun (x,y) => x*y*y).sum

theorem sq (v : Rat) : 0 ≤ v*v := by
  by_cases h : 0 ≤ v
  · exact Rat.mul_nonneg h h
  · have := Rat.mul_nonneg (show 0 ≤ -v by grind) (show 0 ≤ -v by grind)
    grind

theorem centered (l : List (Rat × Rat)) (v : Rat)
    (ok : ∀ w ∈ l, 0 ≤ w.1) :
    0 ≤ second l - 2*v*total l + v*v*weight l := by
  induction l with
  | nil => simp [second,total,weight]; grind
  | cons h t ih =>
    have a := ok h (by simp)
    have b := ih (fun w hw => ok w (by simp [hw]))
    have e := Rat.mul_nonneg a (sq (h.2-v))
    simp only [second, total, weight, List.map_cons, List.sum_cons] at *
    grind

theorem bound (l : List (Rat × Rat)) (ok : ∀ w ∈ l, 0 ≤ w.1) :
    total l * total l ≤ weight l * second l := by
  induction l with
  | nil => simp [total,second,weight]
  | cons h t ih =>
    have a := ok h (by simp)
    have good : ∀ w ∈ t, 0 ≤ w.1 := fun w hw => ok w (by simp [hw])
    have b := ih good
    have e := Rat.mul_nonneg a (centered t h.2 good)
    simp only [second,total,weight,List.map_cons,List.sum_cons] at *
    grind

theorem rounded (y a b l u : Rat) (pos : 0 ≤ y) (lo : l ≤ a) (hi : b ≤ u) :
    l*y-u*y*y ≤ a*y-b*y*y := by
  have := Rat.mul_nonneg (show 0 ≤ a-l by grind) pos
  have := Rat.mul_nonneg (show 0 ≤ u-b by grind) (sq y)
  grind

#print axioms bound
#print axioms shrink
#print axioms rounded
end C90.VariationRebate
