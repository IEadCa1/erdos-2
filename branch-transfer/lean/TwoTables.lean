import Std

/-!
The cancellation in REUSE.md is performed before the intervals are
substituted. Rat suffices after all finite geometric sums are bounded.
-/
namespace C90.TwoTables

structure Row where
  k : Rat
  g : Rat
  old : Rat
  fresh : Rat
  lo : Rat
  hi : Rat
  nk : 0≤k
  ng : 0≤g
  lower : lo≤old
  upper : fresh≤hi
  bigger : old≤fresh
  unit : k+g≤1

def original (a : Row) := a.k*a.old
def increase (a : Row) := (a.k+a.g)*(a.fresh-a.old)
def combined (a : Row) := a.k*a.hi+a.g*(a.hi-a.lo)
def coarse (a : Row) := a.hi-a.lo

theorem enclose (a : Row) :
    original a+increase a≤combined a ∧
    0≤increase a ∧ increase a≤coarse a := by
  have x:=a.lower
  have y:=a.upper
  have b:=a.bigger
  have u:=a.unit
  have f:=a.ng
  have p:=a.nk
  have w:=Rat.mul_nonneg (show 0≤a.k+a.g by grind) (show 0≤a.fresh-a.old by grind)
  have m:=Rat.mul_nonneg (show 0≤1-(a.k+a.g) by grind) (show 0≤a.fresh-a.old by grind)
  have e:=Rat.mul_nonneg p (show 0≤a.hi-a.fresh by grind)
  have h:=Rat.mul_nonneg f (show 0≤a.hi-a.lo-(a.fresh-a.old) by grind)
  unfold original increase combined coarse
  grind

theorem ledger (l : List Row) :
    (l.map original).sum+(l.map increase).sum≤(l.map combined).sum ∧
    0≤(l.map increase).sum ∧ (l.map increase).sum≤(l.map coarse).sum := by
  induction l with
  | nil => simp only [List.map_nil,List.sum_nil]; grind
  | cons a l ih =>
    have x:=enclose a
    simp only [List.map_cons,List.sum_cons]
    grind

theorem signedBase (x q g gLo gHi qLo : Rat)
    (hq : 0≤qLo) (hn : qLo≤q) (hx : x≤q)
    (hp : 0≤gLo) (hl : gLo≤g) (hu : g≤gHi) :
    -(x*g) ≤ -(qLo*gLo)+(q-x)*gHi := by
  have a:=Rat.mul_nonneg (show 0≤q-qLo by grind) hp
  have b:=Rat.mul_nonneg (show 0≤q by grind) (show 0≤g-gLo by grind)
  have c:=Rat.mul_nonneg (show 0≤q-x by grind) (show 0≤gHi-g by grind)
  grind

theorem replace (base tail q old loss rough actual price : Rat)
    (hx : actual=base+tail-q-old) :
    1+(old+loss+rough)-(price+(rough-actual)) =
    1+(base+tail-q)+loss-price := by grind

#print axioms enclose
#print axioms ledger
#print axioms signedBase
#print axioms replace
end C90.TwoTables
