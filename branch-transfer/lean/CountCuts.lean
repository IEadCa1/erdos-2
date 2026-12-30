import Std

/-!
Local steps in COUNT_CUTS.md. All inequality certificates in these
lemmas concern finite rational inputs. The later height envelope and the
global sum over roots are separate parts of the argument.
-/
namespace C90.CountCuts

def pp (a : Rat) : Rat := max a 0

theorem hinge (x y t : Rat) (hx : 0≤x) (hy : 0≤y) (ht : 0≤t) (hu : t≤x+y) :
    pp (x+y-t) - pp (x-t) - pp (y-t) = min (min x y) (min t (x+y-t)) := by
  unfold pp
  grind

theorem gadget (x y a : Rat) (hx : 0≤x) :
    min (min x y) a = min (min x y) (min (x+y) a) := by grind

-- Every prefix refinement need only satisfy the weighted lower
-- inequality on the step. The step difference can have either sign.
theorem telescope (u v a b c x y : Rat)
    (hu : 0≤u) (hv : 0≤v)
    (h : b-a≤x) (k : c-b≤y) :
    (u-v)*b+v*c-u*a ≤ u*x+v*y := by
  have i := Rat.mul_nonneg hu (show 0≤x-(b-a) by grind)
  have j := Rat.mul_nonneg hv (show 0≤y-(c-b) by grind)
  grind

-- The correction to the fourth corner changes the continuation
-- argument by hit - prob * miss. Keep only the lower miss fraction.
theorem preserve (r c prob miss hit localFee fee : Rat)
    (hr : 0≤r) (hc : r≤c) (hp : 0≤prob)
    (hm : 0≤miss) (hh : 0≤hit) (hf : fee≤localFee) :
    (1-c*prob)*miss+fee ≤ miss+r*(hit-prob*miss)+localFee := by
  have a := Rat.mul_nonneg hr hh
  have b := Rat.mul_nonneg (show 0≤c-r by grind) (Rat.mul_nonneg hp hm)
  grind

theorem twoPackets (a b t w : Rat)
    (ha : w≤a) (hb : w≤b) (ht : w≤t) (hw : w≤a+b-t) :
    w ≤ min a t + min b t - t := by grind

theorem oneRow (v w r : Rat) (hr : 0≤r) (h : v≤w) :
    r*v ≤ r*w := by
  have z:=Rat.mul_nonneg hr (show 0≤w-v by grind)
  grind

end C90.CountCuts

#print axioms C90.CountCuts.hinge
#print axioms C90.CountCuts.gadget
#print axioms C90.CountCuts.telescope
#print axioms C90.CountCuts.preserve
#print axioms C90.CountCuts.twoPackets
#print axioms C90.CountCuts.oneRow
