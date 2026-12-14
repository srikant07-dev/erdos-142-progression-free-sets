import Std

/-! Polynomial and scaled budget identities for the untrimmed charts.
The Haar integral and torus arguments remain separate. -/
namespace Cycle2Geometry
open Std Lean.Grind

section Algebra
variable {R : Type} [CommRing R]

theorem centered_expansion (s d x y z : R) :
  (2*s+d)^2*x + (2*s-d)^2*y - 8*s^2*z =
  4*s^2*(x+y-2*z)+4*s*d*(x-y)+d^2*(x+y) := by
  grind

theorem diff_expansion (s d x y : R) :
  (2*s+d)^2*x - (2*s-d)^2*y =
  4*s^2*(x-y)+4*s*d*(x+y)+d^2*(x-y) := by
  grind

theorem same_chart_surplus (d z : R) :
  (4194304*d^2 + 32768*d*z + 512*z^2) -
  (1048576*d^2 + 2048*d^2 + z^2) =
  128*(128*d+z)^2 + 1046528*d^2 + 383*z^2 := by
  grind
end Algebra

section Ordered
variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
    [IsLinearOrder R] [OrderedRing R]

/-- Costs scaled by 2^23. U is the inherited weighted distance
already paid for on both sides. X=d², Y=z², W=(128d+z)². -/
theorem same_chart_budget (X Y W U energy variation height old : R)
    (hx : 0 ≤ X) (hy : 0 ≤ Y) (hw : 0 ≤ W)
    (lower : 2097152*X+128*W+384*Y+U ≤ energy)
    (dv : variation ≤ 1048576*X+Y)
    (dh : height ≤ 2048*X)
    (db : old ≤ U) : variation+height+old ≤ energy := by
  grind

/-- Costs scaled by 16384. X=d² in the opposite chart case
and X=1 for a positive wrap. -/
theorem other_budget (X energy variation distance : R) (hx : 0 ≤ X)
    (lower : 8064*X ≤ energy)
    (dv : variation ≤ 1024*X)
    (db : distance ≤ X) : variation+distance ≤ energy := by
  grind
end Ordered
#print axioms centered_expansion
#print axioms diff_expansion
#print axioms same_chart_surplus
#print axioms same_chart_budget
#print axioms other_budget
end Cycle2Geometry
