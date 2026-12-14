import Init
open Std Lean.Grind
namespace QuarterReview
variable {R : Type} [CommRing R] [LE R] [LT R] [LawfulOrderLT R]
  [IsLinearOrder R] [OrderedRing R]

/-- In log coordinates the r-fold normalization cancels all but r copies
    of the deficit b-A. The two absolute errors are u and v. -/
theorem rich_size {b A r loss u v B count : R}
    (hr : 0 ≤ r) (hA : b - A ≤ loss)
    (hs : -r*b+(r-1)*A-u ≤ B)
    (hm : B+A-b-v ≤ count) :
    -b-r*loss-u-v ≤ count := by
  have h := OrderedRing.mul_le_mul_of_nonneg_left hA hr
  grind

/-- Nonrich high-order branch. X = q*x_0*j and D = delta*j.
    old and next are the logarithms of the normalized power sums. -/
theorem high_step {old next t q j E cost b X D other : R}
    (hq : (t-q)*j ≤ D)
    (hx : X = D) (he : E+cost ≤ D)
    (hb : b ≤ t*j-old+E) (hpoor : other ≤ b-4*D)
    (hpair : q*j-X-cost ≤ next+other) :
    old + D ≤ next := by
  grind

/-- Low row with q possibly below t. The exact slack after subtracting
    the cap and the pairing loss is at least one eighth of the level. -/
theorem low_step {old next q t j E cost b X other : R}
    (hj : 0 ≤ j) (ht : 2*t ≤ 3) (hq : 1 ≤ q)
    (hx : 16*X = q*j)
    (he : 16*(E+cost) ≤ j)
    (hb : b ≤ t*j-old+E) (hpoor : 4*other ≤ 4*b-3*j)
    (hpair : q*j-X-cost ≤ next+other) :
    8*old + j ≤ 8*next := by
  have h1 := OrderedRing.mul_le_mul_of_nonneg_right ht hj
  have h2 := OrderedRing.mul_le_mul_of_nonneg_right hq hj
  grind

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
/-- The high-order reset after clearing the denominator. -/
theorem restart {s t r d : R}
    (hs : (1-5*d)*s = t+(4*r+4)*d) :
    s*(1-4*d)-t-4*r*d = (4+s)*d := by
  grind

/-- Given the scaled reset identity, the absolute errors can be paid
    from the surplus. D = delta*j, H = s*(1-ell)*j and T = t*j. -/
theorem retain {N H T D s b E c U : R}
    (hsize : H - T - U = (4+s)*D)
    (hb : b ≤ T + E)
    (herr : 2*(E+c) ≤ 8*D + s*D)
    (hnew : H - b - U - c ≤ N) :
    s*D ≤ 2*N := by
  grind

/-- Downward variation over a block of high orders, with count n
    expressed in the same scalar ring. -/
theorem variation {n d start finish up down B : R}
    (hstart : start ≤ B) (hend : 0 ≤ finish)
    (hbalance : finish = start + up - down)
    (hsteps : n*d ≤ down) : n*d ≤ B + up := by
  grind

end QuarterReview
#print axioms QuarterReview.rich_size
#print axioms QuarterReview.high_step
#print axioms QuarterReview.low_step
#print axioms QuarterReview.restart
#print axioms QuarterReview.retain

#print axioms QuarterReview.variation
