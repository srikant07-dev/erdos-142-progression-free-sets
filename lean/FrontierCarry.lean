import Std

/-! Algebra of a negative carry in the two-state tower. The unit h is a
quarter turn. This file does not formalize volumes or the transfer. -/
namespace FrontierCarry
open Std Lean.Grind
variable {R : Type} [CommRing R]

theorem exceptional_sum (x y z h : R) (hc : x+z=2*y-4*h) :
    (6*x-4*h)+(6*z-4*h)+(32*h-12*y)=0 := by
  grind

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem other_negative (x y z px py pz h e : R)
    (hc : x+z=2*y-4*h)
    (lx : e ≤ x-px) (lz : e ≤ z-pz) (uy : y-py ≤ 3*h-e)
    (branches : y-py ≤ 2*h-e ∨ 2*h+e ≤ x-px ∨ 2*h+e ≤ z-pz) :
    4*e ≤ 2*py-px-pz := by
  grind

theorem separation (px py pz e d : R)
    (hx : py-px ≤ d) (hz : py-pz ≤ d)
    (gap : 4*e ≤ 2*py-px-pz) : 2*e ≤ d := by
  grind

#print axioms exceptional_sum
#print axioms other_negative
#print axioms separation
end FrontierCarry

