import Std

/-! Local accounting for the total pressure and its surplus fee. -/
namespace C90.Demand

theorem cancelMiss (K k U V d h : Rat)
    (hK : 0≤K) (uk : K+k/2≤3/2) (hu : U≤V+d)
    (hd : 0≤d) (hh : 0≤h) (hk : k≤1) :
    (K+k/2)*U + k*(h+(V+d-U)/2) ≤ (K+k/2)*V + (3/2)*(d+h) := by
  have a:=Rat.mul_nonneg hK (show 0≤V+d-U by grind)
  have b:=Rat.mul_nonneg hd (show 0≤3/2-K-k/2 by grind)
  have c:=Rat.mul_nonneg hh (show 0≤3/2-k by grind)
  grind

theorem keepSurplus (a b c L s : Rat)
    (ha : L≤a) (hb : L≤b) (hc : L≤c)
    (hs : 0≤s) (ht : 3*L+s≤a+b+c) :
    ∃ x y z : Rat, 0≤x ∧ 0≤y ∧ 0≤z ∧ L+x≤a ∧ L+y≤b ∧ L+z≤c ∧ x+y+z=s := by
  let x:=min (a-L) s
  let y:=min (b-L) (s-x)
  refine ⟨x,y,s-x-y,?_⟩
  unfold y x
  grind

theorem priceSurplus (a b c s : Rat) (ha : 0≤a) (hb : 0≤b)
    (hc : 0≤c) (hs : a+b+c=s) :
    a*a+b*b+c*c-a*b-b*c-c*a≤s*s := by
  have i:=Rat.mul_nonneg ha hb
  have j:=Rat.mul_nonneg hb hc
  have k:=Rat.mul_nonneg hc ha
  subst s
  grind

end C90.Demand

#print axioms C90.Demand.cancelMiss
#print axioms C90.Demand.keepSurplus
#print axioms C90.Demand.priceSurplus
