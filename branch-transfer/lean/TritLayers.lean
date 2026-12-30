import Std

/-!
The final arithmetic of TRIT_LAYERS.md. All capitalized scalar names
here stand for the sums of the three cyclic inequalities in the note.
The layer representation of a derivative is a separate argument.
-/
namespace C90.TritLayers

theorem layerOrder (x y a b k : Rat)
    (hk : 0 ≤ k) (ha : 0 ≤ a) (hb : b ≤ y) (gap : (1+k)*y ≤ x) :
    y+k*b ≤ x+k*a := by
  have t := Rat.mul_nonneg hk ha
  have u := Rat.mul_nonneg hk (show 0 ≤ y-b by grind)
  grind

theorem combination (r c a x y p q u v z : Rat)
    (first : 2*(x+y)-3*(r-c)+a ≤ z)
    (second : 2*y+2*u-3*(r-c)+a-2*(3*r+p-2*q)/3 ≤ z)
    (third : v+x-2*(q-2*p)/3 ≤ u)
    (last : x+z ≤ p+v) :
    3*(x+y+c)+(a-y) ≤ 4*r := by
  grind

theorem general (r c a x y p q u v z k : Rat)
    (hk : 0 < k)
    (first : 2*(x+y)-3*(r-c)+a ≤ z)
    (second : k*(2*y+2*u-3*(r-c)+a-z) ≤ 3*r+p-2*q)
    (third : k*(v+x-u) ≤ q-2*p)
    (last : x+z ≤ p+v) :
    2*k*(3*(x+y+c)+(a-y)-4*r)+(2*k-3)*(r-p) ≤ 0 := by
  have l := Rat.mul_nonneg (show 0 ≤ k by grind)
     (show 0 ≤ z-(2*(x+y)-3*(r-c)+a) by grind)
  have m := Rat.mul_nonneg (show 0 ≤ k by grind)
     (show 0 ≤ p+v-(x+z) by grind)
  grind

theorem oneException (r c a x y p z w : Rat)
    (retained : 2*(x+y)-3*(r-c)+a+w ≤ z)
    (chosen : x+z ≤ p+w) :
    3*(x+y+c) ≤ 4*r-(a-y)-(r-p) := by
  grind

#print axioms oneException
#print axioms layerOrder
#print axioms combination
#print axioms general
end C90.TritLayers
