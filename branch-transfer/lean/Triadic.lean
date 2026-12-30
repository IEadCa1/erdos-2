import Std

/-!
First ternary digit. These rational implications check the transitions of
TRIADIC.md after the avoidance, disjointness and rearrangement inputs.
In particular they keep the actual miss term until after clipping.
-/
namespace C90.Triadic

-- Both kinds of earlier assignment are counted in the same preimage.
theorem debit (theta w h d hit : Rat) (hw : 0≤w)
    (eps : Rat) (he : eps≤1-theta) (hb : d+hit+h≤theta*w) :
    eps*w+hit≤w-h-d := by
  have t:=Rat.mul_nonneg (show 0≤1-theta-eps by grind) hw
  grind

-- At most all the overhang can be removed from a fixed color.
theorem clipping (U lo hi baseExt hitUp hitExt M X Y : Rat)
    (h0 : 0≤hitExt) (h1 : 0≤baseExt) (hm : U≤hi+baseExt)
    (hh : M≤hitUp+hitExt-U/2) (hl : lo≤hi)
    (hq : X-Y≤max 0 (M-(hitUp-lo/2))) :
    U/2+X ≤ hi/2+Y+baseExt/2+hitExt := by
  grind

-- The scaled projected obstruction for a first-power odd assignment
-- is tested inside one out of three possible cells of the target.
theorem oddPrice (w m q x z : Rat)
    (he : q*m=w) (hm : 0<m) (hw : w≤1)
    (hx : m*x≤w) (hz : 0≤z) (hp : 3*z≤w-m*x) :
    3*x*z≤q-x := by
  have g:=Rat.mul_nonneg (show 0≤1-m*x by grind) hz
  by_cases h : 3*x*z≤q-x
  · exact h
  · have a:=Rat.mul_pos hm (show 0<3*x*z-(q-x) by grind)
    grind

-- Preserve the full old square, leaving a coefficient for odd sources.
theorem square (a y c b h z g : Rat)
    (hy : a+y=1) (ha : 0≤a) (hz : 0≤z) (hc : b≤c)
    (hr : g≤c-b) (hp : h+z≤y ∨ a=0) :
    (c-b)*a*h+g*a*z+b*y+(c-b)*y*y≤c*y := by
  have yy : y=1-a := by grind
  subst y
  have a1:=Rat.mul_nonneg (show 0≤c-b-g by grind) (Rat.mul_nonneg ha hz)
  rcases hp with x|x
  · have a2:=Rat.mul_nonneg (show 0≤c-b by grind)
      (Rat.mul_nonneg ha (show 0≤1-a-h-z by grind))
    grind
  · subst a
    grind

-- The protected transfer at five. B is the original conditional cap.
theorem five (B d c hold Z E G e : Rat)
    (hc : c≤B) (hd : d+Z≤B) (hh : Z≤hold) (hz : 0≤d)
    (he : 0≤E) (hg : 0≤G) (hs : E≤e+G) :
    let u := max 0 (c-hold)
    u*E-max 0 (u-d)*e≤d*E+(B-d-Z)*G := by
  dsimp
  by_cases h : d≤max 0 (c-hold)
  · have a:=Rat.mul_nonneg (show 0≤max 0 (c-hold)-d by grind)
      (show 0≤e+G-E by grind)
    have b:=Rat.mul_nonneg (show 0≤B-Z-max 0 (c-hold) by grind) hg
    have t : max 0 (max 0 (c-hold)-d) = max 0 (c-hold)-d := by grind
    rw [t]
    grind
  · have a:=Rat.mul_nonneg (show 0≤d-max 0 (c-hold) by grind) he
    have b:=Rat.mul_nonneg (show 0≤B-Z-d by grind) hg
    have t : max 0 (max 0 (c-hold)-d) = 0 := by grind
    rw [t]
    grind

theorem fifthIntercept (B R c hold ratio : Rat) (hr : R=B*ratio)
    (hu : ratio≤1) (hc : max 0 (c-hold)≤B) :
    2*(c-hold)/3-(B-R)≤max 0 (c-hold)*(ratio-1/3) := by
  have a:=Rat.mul_nonneg (show 0≤1-ratio by grind) (show 0≤B-max 0 (c-hold) by grind)
  grind

-- h is the contribution coming from five and b the revised target at seven.
theorem seven (H r hold Z k f : Rat)
    (hk : 0≤k) (hu : k≤1) (hz : 0≤Z) (hb : Z≤hold) (hh : r+Z≤H) :
    let h := k*max 0 (r-f)
    let b := k*max 0 (H-hold-f)
    0≤b-min h b ∧ b-min h b≤k*(H-r) ∧ b-min h b≤H-r-Z := by
  let x := max 0 (H-hold-f)
  let y := max 0 (r-f)
  have a : x-y≤H-r-Z := by unfold x y; grind
  have h1:=Rat.mul_nonneg hk (show 0≤H-r-Z-(x-y) by grind)
  have h2:=Rat.mul_nonneg hk hz
  have h3:=Rat.mul_nonneg (show 0≤1-k by grind) (show 0≤H-r-Z by grind)
  have h4:=Rat.mul_nonneg hk (show 0≤H-r by grind)
  change 0≤k*x-min (k*y) (k*x) ∧ k*x-min (k*y) (k*x)≤k*(H-r) ∧
    k*x-min (k*y) (k*x)≤H-r-Z
  grind

theorem seventhIntercept (H r B hold k : Rat) (hk : 0≤k) :
    k*(r-H/3-2*B/15-2*hold/3)≤
      2*k*max 0 (H-hold-B/5)/3-k*(H-r) := by
  have a:=Rat.mul_nonneg hk (show 0≤max 0 (H-hold-B/5)-(H-hold-B/5) by grind)
  grind

#print axioms debit
#print axioms clipping
#print axioms oddPrice
#print axioms square
#print axioms five
#print axioms fifthIntercept
#print axioms seven
#print axioms seventhIntercept
end C90.Triadic
