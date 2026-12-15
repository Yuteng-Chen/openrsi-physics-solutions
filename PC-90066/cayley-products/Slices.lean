import Std
open Lean.Grind Std
namespace Slices
variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

-- Use one entry per tail eigenvector, repeating multiplicities.
def mass {α : Type} (xs : List α) (f : α → R) := (xs.map f).sum

theorem aggregate {α : Type} (xs : List α) (f g : α → R) (a : R)
    (slice : ∀ i, a * g i ≤ f i) :
    a * mass xs g ≤ mass xs f := by
  induction xs with
  | nil => simp [mass] <;> grind
  | cons i xs ih =>
    have h := slice i
    simp only [mass, List.map_cons, List.sum_cons] at *
    grind

-- The input contains the analytic one-coordinate inequalities and the
-- spectral decompositions. A step removes the first coordinate.
inductive Chain : List R → R → R → Prop where
  | stop (t : R) : Chain [] t t
  | step {α : Type} (xs : List α) (f g : α → R) (a t : R) (rest : List R)
      (ha : 0 ≤ a) (slice : ∀ i, a * g i ≤ f i)
      (tail : Chain rest (mass xs g) t) :
      Chain (a :: rest) (mass xs f) t

def weight : List R → R
  | [] => 1
  | a :: as => a * weight as

theorem productBound {as : List R} {total t : R} (h : Chain as total t) :
    weight as * t ≤ total := by
  induction h with
  | stop t => simp [weight] <;> grind
  | step xs f g a t rest ha slice tail ih =>
    have h1 := OrderedRing.mul_le_mul_of_nonneg_left ih ha
    have h2 := aggregate xs f g a slice
    simp only [weight]
    grind

#print axioms aggregate
#print axioms productBound
end Slices
