import Std

/-!
Height certificates on scaled integers and in general ordered rings.
Heights and scores have common positive unit u in the construction.
The torus integration is separate.
-/
namespace Cycle1Height

/-- A target of one half would use three low heights. -/
theorem half_target_impossible (u x y z a b c : Int)
    (target : 2 * (x + y + z) = u)
    (lowX : u - 2*x < a) (lowY : u - 2*y < b) (lowZ : u - 2*z < c)
    (cap : a+b+c ≤ 2*u) : False := by
  omega

/-- The dangerous height wrap forces both endpoints low and the middle high.
The three score inequalities then contradict the inherited cap. -/
theorem negative_wrap_impossible (u x y z a b c : Int)
    (xp : 0 < x) (zp : 0 < z) (yh : 4*y < 3*u)
    (wrap : x+z-2*y = -u)
    (lowX : 2*x < u → u - 2*x < a)
    (highY : u < 2*y → 4*y - 2*u < b)
    (lowZ : 2*z < u → u - 2*z < c)
    (cap : a+b+c ≤ 2*u) : False := by
  omega

/-- With zero wrap and opposite charts, the positive part gives the seam gap.
The hinge here is measured in doubled height units. -/
theorem seam_surplus (u x y z e : Int)
    (left : 2*x ≤ u-e) (right : u+e ≤ 2*z)
    (midpoint : x+z = 2*y) :
    e ≤ max (2*x-u) 0 + max (2*z-u) 0 - 2*max (2*y-u) 0 := by
  omega

/-- With positive wrap the second numerator in the square identity
is at least the unit. -/
theorem wrap_surplus (u x y z : Int) (yp : 0 ≤ y)
    (wrap : x+z-2*y = u) : u ≤ x+z+2*y := by
  omega

/-- Exact integer separation of the proposed rate and coefficient cuts. -/
theorem rate_separation :
    (580042914029400597 : Nat) < 580042914029400614 ∧
    (2087396825661881053 : Nat) + 55 = 2087396825661881108 := by
  decide

#print axioms half_target_impossible
#print axioms negative_wrap_impossible
#print axioms seam_surplus
#print axioms wrap_surplus
#print axioms rate_separation

section OrderedHeights
open Std Lean.Grind
variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R]

theorem ordered_negative_wrap (u x y z a b c : R)
    (xp : 0 < x) (zp : 0 < z) (yh : 4*y < 3*u)
    (wrap : x+z-2*y = -u)
    (lowX : 2*x < u → u - 2*x < a)
    (highY : u < 2*y → 4*y - 2*u < b)
    (lowZ : 2*z < u → u - 2*z < c)
    (cap : a+b+c ≤ 2*u) : False := by
  grind

theorem ordered_half_target (u x y z a b c : R)
    (target : 2 * (x + y + z) = u)
    (lowX : u - 2*x < a) (lowY : u - 2*y < b) (lowZ : u - 2*z < c)
    (cap : a+b+c ≤ 2*u) : False := by
  grind

theorem ordered_seam [DecidableLE R] (u x y z e : R)
    (left : 2*x ≤ u-e) (right : u+e ≤ 2*z) (midpoint : x+z = 2*y) :
    e ≤ (2*z-u) - 2 * (if 2*y ≤ u then 0 else 2*y-u) := by
  split <;> grind

theorem ordered_clipped_target (x y z a b c slope : R)
    (target : 2 * (x + y + z) = 3)
    (sx : 6*a ≤ 4 + 3*slope*(1-2*x))
    (sy : 6*b ≤ 4 + 3*slope*(1-2*y))
    (sz : 6*c ≤ 4 + 3*slope*(1-2*z)) : a+b+c ≤ 2 := by
  have h := congrArg (fun w : R => 3*slope*w) target
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem square_identity (x y z : R) :
    2*(x*x+z*z-2*y*y) = (x-z)*(x-z)+(x+z-2*y)*(x+z+2*y) := by
  grind

#print axioms ordered_negative_wrap
#print axioms ordered_half_target
#print axioms ordered_seam
#print axioms ordered_clipped_target
#print axioms square_identity
end OrderedHeights
end Cycle1Height

