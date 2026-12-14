import Std

/-! A finite Gram-matrix argument for the upper-bound work on Erdős #142.
All coordinates and samples are explicit lists. Sample weights may encode
uniform probabilities, multiplicities, or arbitrary coefficients.
The analytic norm estimates and density iteration are separate. -/

namespace Cycle5Tensor
open Std Lean.Grind

variable {R I J X Y : Type} [CommRing R]

def dot (is : List I) (v w : I → R) : R :=
  match is with
  | [] => 0
  | i :: rest => v i * w i + dot rest v w

theorem dot_append (is js : List I) (v w : I → R) :
    dot (is ++ js) v w = dot is v w + dot js v w := by
  induction is with
  | nil => simp only [List.nil_append, dot]; grind
  | cons i is ih => simp only [List.cons_append, dot, ih]; grind

theorem dot_row (i : I) (js : List J) (v w : I → R) (s t : J → R) :
    dot (js.map (fun j => (i,j))) (fun a => v a.1 * s a.2)
      (fun a => w a.1 * t a.2) = v i * w i * dot js s t := by
  induction js with
  | nil => simp only [List.map_nil, dot]; grind
  | cons j js ih => simp only [List.map_cons, dot, ih]; grind

theorem dot_product (is : List I) (js : List J) (v w : I → R) (s t : J → R) :
    dot (is.flatMap (fun i => js.map (fun j => (i,j))))
      (fun a => v a.1 * s a.2) (fun a => w a.1 * t a.2) =
      dot is v w * dot js s t := by
  induction is with
  | nil => simp only [List.flatMap_nil, dot]; grind
  | cons i is ih =>
    rw [List.flatMap_cons, dot_append, dot_row, ih, dot]
    grind

/-- Every entrywise natural power of a finite Gram matrix is a Gram matrix.
The same feature map works simultaneously for every pair of vectors. -/
theorem tensor_representation (is : List I) (p : Nat) :
    ∃ (K : Type) (ks : List K) (T : (I → R) → K → R),
      ∀ v w, dot ks (T v) (T w) = dot is v w ^ p := by
  induction p with
  | zero =>
    refine ⟨Unit, [()], fun _ _ => 1, ?_⟩
    intro v w
    rw [Semiring.pow_zero, dot, dot]
    grind
  | succ p ih =>
    obtain ⟨K, ks, T, ht⟩ := ih
    refine ⟨K × I, ks.flatMap (fun k => is.map (fun i => (k,i))),
      fun v a => T v a.1 * v a.2, ?_⟩
    intro v w
    rw [dot_product, ht, Semiring.pow_succ]

def weighted (xs : List X) (a f : X → R) : R :=
  match xs with
  | [] => 0
  | x :: rest => a x * f x + weighted rest a f

def combine (xs : List X) (a : X → R) (v : X → I → R) (i : I) : R :=
  weighted xs a (fun x => v x i)

theorem dot_comm (is : List I) (v w : I → R) : dot is v w = dot is w v := by
  induction is with
  | nil => rfl
  | cons i is ih => simp only [dot, ih]; grind

theorem dot_linear (is : List I) (a : R) (v w z : I → R) :
    dot is (fun i => a*v i + w i) z = a * dot is v z + dot is w z := by
  induction is with
  | nil => simp only [dot]; grind
  | cons i is ih => simp only [dot, ih]; grind

theorem dot_combine (is : List I) (xs : List X) (a : X → R)
    (v : X → I → R) (z : I → R) :
    dot is (combine xs a v) z = weighted xs a (fun x => dot is (v x) z) := by
  induction xs with
  | nil =>
    induction is with
    | nil => rfl
    | cons i is ih =>
      rw [dot, ih]
      simp only [combine, weighted]
      grind
  | cons x xs ih =>
    change dot is (fun i => a x * v x i + combine xs a v i) z =
      a x * dot is (v x) z + weighted xs a (fun y => dot is (v y) z)
    rw [dot_linear, ih]

/-- Double weighted average of a powered inner product. -/
def moment (is : List I) (p : Nat) (xs : List X) (ys : List Y)
    (a : X → R) (b : Y → R) (v : X → I → R) (w : Y → I → R) : R :=
  weighted xs a (fun x => weighted ys b (fun y => dot is (v x) (w y) ^ p))

theorem moment_identity (is : List I) (p : Nat) (ks : List J)
    (T : (I → R) → J → R) (ht : ∀ v w, dot ks (T v) (T w) = dot is v w ^ p)
    (xs : List X) (ys : List Y) (a : X → R) (b : Y → R)
    (v : X → I → R) (w : Y → I → R) :
    moment is p xs ys a b v w =
      dot ks (combine xs a (fun x => T (v x))) (combine ys b (fun y => T (w y))) := by
  rw [dot_combine]
  unfold moment
  apply congrArg (weighted xs a)
  funext x
  rw [dot_comm, dot_combine]
  apply congrArg (weighted ys b)
  funext y
  rw [dot_comm ks (T (w y)), ht]

variable [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]

theorem gram_nonneg (is : List I) (v w : I → R) (a b : R) :
    0 ≤ a^2 * dot is v v + b^2 * dot is w w - 2*a*b * dot is v w := by
  induction is with
  | nil => simp only [dot]; grind
  | cons i is ih =>
    have hs := OrderedRing.sq_nonneg (a := a*v i - b*w i)
    simp only [dot]
    grind

theorem cauchy (is : List I) (v w : I → R) :
    (dot is v w)^2 ≤ dot is v v * dot is w w := by
  induction is with
  | nil => simp only [dot]; grind
  | cons i is ih =>
    have hg := gram_nonneg is v w (w i) (v i)
    simp only [dot]
    grind

/-- Tensor Cauchy–Schwarz for all natural powers, including the even powers
used on differences of vectors against translated vectors. -/
theorem tensor_cauchy (is : List I) (p : Nat) (xs : List X) (ys : List Y)
    (a : X → R) (b : Y → R) (v : X → I → R) (w : Y → I → R) :
    (moment is p xs ys a b v w)^2 ≤
      moment is p xs xs a a v v * moment is p ys ys b b w w := by
  obtain ⟨J, ks, T, ht⟩ := tensor_representation (R := R) is p
  rw [moment_identity is p ks T ht, moment_identity is p ks T ht,
    moment_identity is p ks T ht]
  exact cauchy ks _ _

omit [LE R] [LT R] [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R] in
theorem dot_sub (is : List I) (v w z : I → R) :
    dot is (fun i => v i - w i) z = dot is v z - dot is w z := by
  induction is with
  | nil => simp only [dot]; grind
  | cons i is ih => simp only [dot, ih]; grind

/-- The rows of v have Gram kernel F. The translated rows w have the same
Gram kernel, and the cross kernel is G. Each x indexes two endpoints l x
and r x. Thus the shifted one-sided difference is controlled entirely by
unshifted moments, even if the sample lists have repeated elements. -/
theorem difference_cauchy (is : List I) (p : Nat) (xs : List X) (ys : List Y)
    (a : X → R) (b : Y → R) (l r : X → Y) (v w : Y → I → R)
    (F G : Y → Y → R)
    (hv : ∀ y z, dot is (v y) (v z) = F y z)
    (hw : ∀ y z, dot is (w y) (w z) = F y z)
    (hg : ∀ y z, dot is (v y) (w z) = G y z) :
    (weighted xs a (fun x => weighted ys b (fun y =>
      (G (l x) y - G (r x) y)^p)))^2 ≤
    weighted xs a (fun x => weighted xs a (fun t =>
      ((F (l x) (l t) - F (l x) (r t)) -
       (F (r x) (l t) - F (r x) (r t)))^p)) *
    weighted ys b (fun y => weighted ys b (fun z => (F y z)^p)) := by
  have hsub (u z d : Y) :
      dot is (v u) (fun i => v z i - v d i) = F u z - F u d := by
    rw [dot_comm, dot_sub, dot_comm is (v z), dot_comm is (v d), hv, hv]
  have h := tensor_cauchy is p xs ys a b
    (fun x i => v (l x) i - v (r x) i) w
  simp only [moment, dot_sub, hsub, hg, hw] at h
  exact h

#print axioms tensor_representation
#print axioms moment_identity
#print axioms tensor_cauchy
#print axioms difference_cauchy

end Cycle5Tensor
