/-
  PC-90066. Arithmetic and spectral estimates in a linearly ordered
  commutative ring, Lean 4.35.0 with Std only. No floating-point inputs.
-/
import Std
set_option maxHeartbeats 1500000
set_option maxRecDepth 4096

open Lean.Grind Std
namespace Quadric
variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

theorem sqNonneg (x : R) : 0 ≤ x*x := by
  by_cases h : 0 ≤ x
  · exact OrderedRing.mul_nonneg h h
  · have := OrderedRing.mul_nonneg (show 0 ≤ -x by grind) (show 0 ≤ -x by grind)
    grind

theorem sqMono {x y : R} (hx : 0 ≤ x) (h : x ≤ y) : x*x ≤ y*y := by
  have := OrderedRing.mul_nonneg (show 0 ≤ y-x by grind) (show 0 ≤ y+x by grind)
  grind

/-- Polynomial lower envelope for sqrt(6-d). Constants are rounded
    against the desired inequality. The coefficients work uniformly. -/
theorem lowerEnvelope (z d : R) (hz : 0 ≤ z) (hd : 0 ≤ d)
    (he : z*z + d = 6) (hb : 4*(d*d) ≤ 27) :
    244948 ≤ 100000*z + 20413*d + 1108*(d*d) := by
  have dd := sqNonneg d
  have ds : 5*d < 13 := by
    by_cases k : 13 ≤ 5*d
    · have := sqMono (show (0:R) ≤ 13 by grind) k
      grind
    · grind
  have zs : 1843 < 1000*z := by
    by_cases k : 1000*z ≤ 1843
    · have := sqMono (show 0 ≤ 1000*z by grind) k
      grind
    · grind
  let x := 244948 - 100000*z
  by_cases hx : 0 ≤ x
  · have q : 489896*x ≤ x*x + 10000000000*d := by
      unfold x
      grind
    have p : 429248*x ≤ 10000000000*d := by
      have mul := OrderedRing.mul_le_mul_of_nonneg_right
        (show 429248 ≤ 244948+100000*z by grind) hx
      unfold x at *
      grind
    have p2 := sqMono (show 0 ≤ 429248*x by grind) p
    have xx : x*x ≤ 489896*1108*(d*d) := by grind
    grind
  · grind

/-- A sum indexed by the list, with repeated entries counted separately. -/
def total {α : Type} (xs : List α) (f : α → R) : R :=
  match xs with
  | [] => 0
  | x :: rest => f x + total rest f

def countR (xs : List R) := total xs (fun _ => (1 : R))
def deficit (z : R) := 6-z*z
def squares (z : R) := z*z
def fourth (z : R) := (z*z)*(z*z)
def dSquare (z : R) := (6-z*z)*(6-z*z)

def natural : Nat → R
  | 0 => 0
  | n+1 => 1+natural n

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem countNat (xs : List R) : countR xs = natural xs.length := by
  induction xs with
  | nil => rfl
  | cons z xs ih =>
    simp only [countR, total, List.length_cons, natural] at *
    rw [ih]

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem countPadded (xs : List R) (h : xs.length = 21) : countR xs = 21 := by
  rw [countNat, h]
  simp only [natural]
  grind

theorem massMoments (xs : List R) :
    total xs deficit = 6*countR xs - total xs squares ∧
    total xs dSquare = 36*countR xs - 12*total xs squares + total xs fourth := by
  induction xs with
  | nil => simp only [countR,total]; grind
  | cons z xs ih =>
    simp only [countR, total, deficit, dSquare, squares, fourth] at *
    grind

theorem nonnegativeSum {α : Type} (xs : List α) (f : α → R)
    (hf : ∀ x ∈ xs, 0 ≤ f x) : 0 ≤ total xs f := by
  induction xs with
  | nil => simp only [total]; grind
  | cons x xs ih =>
    have hx := hf x (by simp)
    have ht := ih (by intro y hy; exact hf y (by simp [hy]))
    simp only [total]
    grind

theorem sumEnvelope (xs : List R)
    (hz : ∀ z ∈ xs, 0 ≤ z ∧ z*z ≤ 6) (hb : 4*total xs dSquare ≤ 27) :
    244948*countR xs ≤ 100000*total xs id +
      20413*total xs deficit + 1108*total xs dSquare := by
  induction xs with
  | nil => simp only [total, countR]; grind
  | cons z xs ih =>
    have head := hz z (by simp)
    have tail := nonnegativeSum xs dSquare (by intro x _; exact sqNonneg (6-x*x))
    have sq : 0 ≤ dSquare z := sqNonneg (6-z*z)
    simp only [total] at hb
    have one := lowerEnvelope z (deficit z) head.1
      (by unfold deficit; grind) (by unfold deficit; grind)
      (show 4*dSquare z ≤ 27 by grind)
    have rest := ih (by intro y hy; exact hz y (by simp [hy])) (by grind)
    change 244948 ≤ 100000*z + 20413*deficit z + 1108*dSquare z at one
    simp only [countR, total, id_eq] at *
    grind

/-- Trace hypotheses for an arbitrary four-deletion, no graph structure needed.
    Pad the at most 21 nonnegative eigenvalues with zeroes as needed.
    xs stores their nonnegative square roots, with multiplicities.
    -s is the single negative eigenvalue and u is its absolute square root.
    e is the number of edges among the four deleted vertices. -/
structure Spectrum (xs : List R) (s u e : R) : Prop where
  size : xs.length = 21
  domain : ∀ z ∈ xs, 0 ≤ z ∧ z*z ≤ 6
  negativeRoot : 0 ≤ u ∧ u*u = s
  edges : 0 ≤ e ∧ e ≤ 6
  rayleigh : 1452 + e ≤ 108*s
  trace : total xs squares - s = 108
  traceSquare : 2*(total xs fourth + s*s) = 1776 + e

theorem momentBounds {xs : List R} {s u e : R} (h : Spectrum xs s u e) :
    9*total xs deficit ≤ 41 ∧ 4*total xs dSquare ≤ 27 ∧ 11 ≤ 3*u := by
  have nc := countPadded xs h.size
  have mm := massMoments xs
  have tr := h.trace
  have ts := h.traceSquare
  have eg := h.edges
  have ry := h.rayleigh
  have tangent := sqNonneg (2*s-27)
  have ur := h.negativeRoot
  have ulo : 11 ≤ 3*u := by
    by_cases k : 3*u ≤ 11
    · have fin := sqMono (show 0 ≤ 3*u by grind) k
      have cmp := OrderedRing.mul_nonneg (show 0 ≤ 11-3*u by grind)
        (show 0 ≤ 3*u by grind)
      grind
    · grind
  grind

/-- The strict 27.1 lower margin after the Rayleigh and trace calculations.
    10 L^2 > 108 * 271, where L is the trace of the square root of |F|. -/
theorem spectralMargin {xs : List R} {s u e : R} (h : Spectrum xs s u e) :
    108*271 < 10*((total xs id+u)*(total xs id+u)) := by
  have mm := momentBounds h
  have ce := countPadded xs h.size
  have env := sumEnvelope xs h.domain mm.2.1
  have lower : 541 ≤ 10*(total xs id +u) := by grind
  have comp := sqMono (show (0:R) ≤ 541 by grind) lower
  grind


theorem squareMember {z : R} {xs : List R} (hz : z ∈ xs) :
    dSquare z ≤ total xs dSquare := by
  induction xs with
  | nil => simp at hz
  | cons x xs ih =>
    have tail := nonnegativeSum xs dSquare (by intro y _; exact sqNonneg (6-y*y))
    have head : 0 ≤ dSquare x := sqNonneg (6-x*x)
    simp only [List.mem_cons] at hz
    simp only [total]
    rcases hz with rfl | hz
    · grind
    · have := ih hz
      grind

/-- In particular no entry in the padded list can be a zero. -/
theorem rankWitness {xs : List R} {s u e : R} (h : Spectrum xs s u e)
    {z : R} (hz : z ∈ xs) : 17 < 5*(z*z) := by
  have b := (momentBounds h).2.1
  have m := squareMember hz
  have lo : 4*((6-z*z)*(6-z*z)) ≤ 27 := by
    change 4*dSquare z ≤ 27
    grind
  by_cases g : 13 ≤ 5*(6-z*z)
  · have := sqMono (show (0:R) ≤ 13 by grind) g
    grind
  · grind

/-- Sum of the 22 exceptional absolute adjacency eigenvalues divided by two.
    The hypothesis s ≤ 14 comes from interlacing. -/
theorem exceptionalMass {xs : List R} {s u e : R} (h : Spectrum xs s u e)
    (hs : s ≤ 14) : 1 + s + total xs (fun z => z*z-1) ≤ 116 := by
  have lin : ∀ ys : List R,
      total ys (fun z => z*z-1) = total ys squares - countR ys := by
    intro ys
    induction ys with
    | nil => simp only [countR,total]; grind
    | cons z ys ih =>
      simp only [countR,total,squares] at *
      grind
  have := lin xs
  have ce := countPadded xs h.size
  have tr := h.trace
  grind

/-- The endpoint for 1 ≤ p ≤ 12, q ≤ 12/13.
    K = 22(116/22)^(12/13)(220/271)^(11/13).
    The graph estimate needs K ≤ 86. -/
theorem thirteenth (K : R)
    (hk : K^13*271^11 ≤ 22*116^12*220^11) : K ≤ 86 := by
  by_cases h : 86 ≤ K
  · have m : ∀ n : Nat, (86 : R)^n ≤ K^n ∧ 0 ≤ (86:R)^n := by
      intro n
      induction n with
      | zero => grind
      | succ n ih =>
        have a := OrderedRing.mul_le_mul_of_nonneg_right ih.1 (show 0 ≤ K by grind)
        have b := OrderedRing.mul_le_mul_of_nonneg_left h ih.2
        have c := OrderedRing.mul_nonneg ih.2 (show (0:R) ≤ 86 by grind)
        rw [Semiring.pow_succ, Semiring.pow_succ]
        grind
    have e := (m 13).1
    grind
  · grind

/-- Numerical inputs when G = (271/220)^(2q-1) and 1/2 ≤ q ≤ 12/13.
    P/G ≤ K follows from the power mean and monotonicity of real powers. -/
theorem absorptionCoefficient {G K P : R} (hG : 1 ≤ G)
    (hk : K^13*271^11 ≤ 22*116^12*220^11) (hp : P ≤ K*G) : P ≤ 86*G := by
  have a := OrderedRing.mul_le_mul_of_nonneg_right (thirteenth K hk)
    (show 0 ≤ G by grind)
  grind

/-- Combine both estimates without dividing by P. Multiply the first
    by G-1 and add the second. -/
theorem absorb {G K P L r X Y T : R} (hG : 1 ≤ G)
    (hk : K^13*271^11 ≤ 22*116^12*220^11) (hp : P ≤ K*G)
    (hL : G*r ≤ L) (hX : 0 ≤ X) (hY : 0 ≤ Y)
    (small : 86*Y ≤ T) (pencil : L*X + (86-P)*Y ≤ T) :
    r*X ≤ T := by
  have c := absorptionCoefficient hG hk hp
  have lower := OrderedRing.mul_le_mul_of_nonneg_right hL hX
  have cost := OrderedRing.mul_le_mul_of_nonneg_right c hY
  have extra := OrderedRing.mul_le_mul_of_nonneg_left small (show 0 ≤ G-1 by grind)
  have core : G*(r*X-T) ≤ 0 := by grind
  by_cases h : T < r*X
  · have := OrderedRing.mul_pos (show 0 < G by grind) (show 0 < r*X-T by grind)
    grind
  · grind

/-- The exceptional-pencil estimate is summed with multiplicities.
    No index set needs a decidable equality. -/
theorem sumLoss {α : Type} (xs : List α) (f a b : α → R) (X Y : R)
    (h : ∀ i ∈ xs, a i*X - b i*Y ≤ f i) :
    total xs a*X - total xs b*Y ≤ total xs f := by
  induction xs with
  | nil => simp only [total]; grind
  | cons z xs ih =>
    have head := h z (by simp)
    have tail := ih (by intro i hi; exact h i (by simp [hi]))
    simp only [total]
    grind

/-- One spectral-grid step. a,b are the two powered scalar coefficients
    over the exceptional list. K,G are the two power ratios above. -/
theorem oneStep {α : Type} (xs : List α) (f a b : α → R)
    {G K r X Y : R} (hG : 1 ≤ G) (hk : K^13*271^11 ≤ 22*116^12*220^11)
    (hp : total xs b ≤ K*G)
    (hL : G*r ≤ total xs a) (hX : 0 ≤ X) (hY : 0 ≤ Y)
    (hn : ∀ i ∈ xs, 0 ≤ f i)
    (h : ∀ i ∈ xs, a i*X - b i*Y ≤ f i) :
    r*X ≤ 86*Y + total xs f := by
  have sums := sumLoss xs f a b X Y h
  have nonnegative := nonnegativeSum xs f hn
  exact absorb hG hk hp hL hX hY (by grind) (by grind)

/-- Coordinate values are either the common spectral value, of multiplicity
    86, or an entry of the exceptional list. 'none' represents the former.
    The function w evaluates partial tuples with all missing inputs set to zero. -/
def grid {α : Type} (xs : List α) (w : List (Option α) → R)
    (ys : List (Option α)) : Nat → R
  | 0 => w ys
  | k+1 => 86*grid xs w (none :: ys) k +
      total xs (fun x => grid xs w (some x :: ys) k)

theorem scaledSum {α : Type} (xs : List α) (f g : α → R) (a : R)
    (h : ∀ x ∈ xs, a*f x ≤ g x) : a*total xs f ≤ total xs g := by
  induction xs with
  | nil => simp only [total]; grind
  | cons z xs ih =>
    have head := h z (by simp)
    have tail := ih (by intro i hi; exact h i (by simp [hi]))
    simp only [total]
    grind

theorem powNonneg {a : R} (ha : 0 ≤ a) (k : Nat) : 0 ≤ a^k := by
  induction k with
  | zero => grind
  | succ k ih =>
    have := OrderedRing.mul_nonneg ih ha
    rw [Semiring.pow_succ]
    grind

theorem iterate {α : Type} (xs : List α) (w : List (Option α) → R)
    {r : R} (hr : 0 ≤ r)
    (step : ∀ ys, r*w ys ≤ 86*w (none :: ys) + total xs (fun x => w (some x :: ys)))
    (k : Nat) (ys : List (Option α)) :
    r^k * w ys ≤ grid xs w ys k := by
  induction k generalizing ys with
  | zero => simp only [grid]; grind
  | succ k ih =>
    have hcommon := ih (none :: ys)
    have hextra := scaledSum xs (fun x => w (some x :: ys))
         (fun x => grid xs w (some x :: ys) k) (r^k) (by intro x _; exact ih _)
    have scaled := OrderedRing.mul_le_mul_of_nonneg_left (step ys) (powNonneg hr k)
    rw [Semiring.pow_succ, grid]
    grind


/-- Combining the exceptional-pencil bound and the full-power induction. -/
theorem gridBound {α : Type} (xs : List α) (w : List (Option α) → R)
    (a b : α → R) {G K r : R} (hr : 0 ≤ r) (hG : 1 ≤ G) (hk : K^13*271^11 ≤ 22*116^12*220^11)
    (hp : total xs b ≤ K*G)
    (hL : G*r ≤ total xs a)
    (hn : ∀ ys, 0 ≤ w ys)
    (h : ∀ ys i, i ∈ xs → a i*w ys - b i*w (none :: ys) ≤ w (some i :: ys))
    (k : Nat) : r^k * w [] ≤ grid xs w [] k := by
  apply iterate xs w hr
  intro ys
  exact oneStep xs (fun i => w (some i :: ys)) a b hG hk hp hL
    (hn ys) (hn _) (by intro i _; exact hn _) (h ys)

/- Soundness of the independent integer Gram-residual test for theta. -/

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem sumAdd {α : Type} (xs : List α) (f g : α → R) :
    total xs (fun i => f i + g i) = total xs f + total xs g := by
  induction xs with
  | nil => simp only [total]; grind
  | cons i xs ih => simp only [total]; grind

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem sumZero {α : Type} (xs : List α) :
    total xs (fun _ => (0:R)) = 0 := by
  induction xs with
  | nil => rfl
  | cons i xs ih => simp only [total]; grind

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem sumSwap {α β : Type} (xs : List α) (ys : List β) (f : α → β → R) :
    total xs (fun i => total ys (fun j => f i j)) =
    total ys (fun j => total xs (fun i => f i j)) := by
  induction xs with
  | nil => simp only [total, sumZero]
  | cons i xs ih =>
    simp only [total]
    rw [sumAdd, ih]

theorem entry {a c v x y : R} (ha : -a ≤ c ∧ c ≤ a)
    (hx : -(x+y) ≤ 2*v ∧ 2*v ≤ x+y) :
    0 ≤ 2*(c*v) + a*x + a*y := by
  have pos := OrderedRing.mul_nonneg (show 0 ≤ a+c by grind)
    (show 0 ≤ x+y+2*v by grind)
  have neg := OrderedRing.mul_nonneg (show 0 ≤ a-c by grind)
    (show 0 ≤ x+y-2*v by grind)
  grind

theorem rowEstimate {α : Type} (xs : List α)
    (a c v x : α → R) (y : R)
    (ha : ∀ j ∈ xs, -a j ≤ c j ∧ c j ≤ a j)
    (hv : ∀ j ∈ xs, -(y+x j) ≤ 2*v j ∧ 2*v j ≤ y+x j) :
    0 ≤ 2*total xs (fun j => c j*v j) + total xs a * y +
      total xs (fun j => a j*x j) := by
  induction xs with
  | nil => simp only [total]; grind
  | cons j xs ih =>
    have cur := entry (ha j (by simp)) (hv j (by simp))
    have tail := ih (by intro k hk; exact ha k (by simp [hk]))
      (by intro k hk; exact hv k (by simp [hk]))
    simp only [total]
    grind

theorem weightedSum {α : Type} (xs : List α) (f g h x : α → R) (δ : R)
    (lower : ∀ i ∈ xs, 2*(δ*x i) + f i ≤ 2*h i + g i) :
    2*(δ*total xs x) + total xs f ≤ 2*total xs h + total xs g := by
  induction xs with
  | nil => simp only [total]; grind
  | cons i xs ih =>
    have head := lower i (by simp)
    have tail := ih (by intro k hk; exact lower k (by simp [hk]))
    simp only [total]
    grind

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem sumScale {α : Type} (xs : List α) (f : α → R) (t : R) :
    total xs (fun i => f i * t) = total xs f * t := by
  induction xs with
  | nil => simp only [total]; grind
  | cons i xs ih => simp only [total]; grind

omit [LE R] [LT R] [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R] in
theorem weightedSymmetry {α : Type} (xs : List α) (a : α → α → R) (x : α → R)
    (sym : ∀ i j, a i j = a j i) :
    total xs (fun i => total xs (fun j => a i j*x j)) =
    total xs (fun i => total xs (a i) * x i) := by
  rw [sumSwap xs xs (fun i j => a i j*x j)]
  congr 1
  funext j
  have e : (fun i => a i j*x j) = (fun i => a j i*x j) := by
    funext i
    rw [sym i j]
  rw [e, sumScale]

/-- d is the diagonal of the residual matrix. c is its off-diagonal
    part with zero diagonal, bounded in absolute value by the symmetric a.
    x is the diagonal of a feasible theta matrix v. The inequalities on
    v follow from PSD tested on the vectors e_i + e_j and e_i - e_j. -/
theorem gramResidual {α : Type} (xs : List α) (d x : α → R)
    (a c v : α → α → R) (δ : R)
    (sym : ∀ i j, a i j = a j i)
    (slack : ∀ i ∈ xs, δ + total xs (a i) ≤ d i)
    (nn : ∀ i ∈ xs, 0 ≤ x i)
    (bounds : ∀ i ∈ xs, ∀ j ∈ xs, -a i j ≤ c i j ∧ c i j ≤ a i j)
    (psd : ∀ i ∈ xs, ∀ j ∈ xs,
      -(x i+x j) ≤ 2*v i j ∧ 2*v i j ≤ x i+x j) :
    δ*total xs x ≤ total xs
      (fun i => d i*x i + total xs (fun j => c i j*v i j)) := by
  have step : ∀ i ∈ xs, 2*(δ*x i) + total xs (a i)*x i ≤
      2*(d i*x i + total xs (fun j => c i j*v i j)) +
      total xs (fun j => a i j*x j) := by
    intro i hi
    have row := rowEstimate xs (a i) (c i) (v i) x (x i) (bounds i hi) (psd i hi)
    have diag := OrderedRing.mul_le_mul_of_nonneg_right (slack i hi) (nn i hi)
    grind
  have res := weightedSum xs (fun i => total xs (a i)*x i)
    (fun i => total xs (fun j => a i j*x j))
    (fun i => d i*x i + total xs (fun j => c i j*v i j)) x δ step
  rw [weightedSymmetry xs a x sym] at res
  grind

/-- The scalar conclusion for the alternative integer verification.
    Gram is the trace product of B B^T with the theta matrix and is
    nonnegative by PSD. The equation records the dual identity after
    trace-one normalization and edge-zero cancellation. -/
theorem thetaBound {h Gram residual score δ : R}
    (hp : 0 < δ) (hr : δ ≤ residual) (hg : 0 ≤ Gram)
    (dual : h*h*(270450 - 10000*score) = Gram + residual) :
    1000*score < 27045 := by
  by_cases k : 27045 ≤ 1000*score
  · have := OrderedRing.mul_nonneg (sqNonneg h)
      (show 0 ≤ 10000*score - 270450 by grind)
    grind
  · grind

/-- End-to-end scalar theta implication. Each element of gramTerms is
    the PSD quadratic form of the theta matrix on one column of B.
    The only dual identity used is the explicit trace-product identity. -/
theorem thetaScore {α : Type} (xs : List α) (d x : α → R)
    (a c v : α → α → R) (δ h score : R) (gramTerms : List R)
    (hp : 0 < δ) (sym : ∀ i j, a i j = a j i)
    (slack : ∀ i ∈ xs, δ + total xs (a i) ≤ d i)
    (nn : ∀ i ∈ xs, 0 ≤ x i)
    (trace : total xs x = 1)
    (bounds : ∀ i ∈ xs, ∀ j ∈ xs, -a i j ≤ c i j ∧ c i j ≤ a i j)
    (psd : ∀ i ∈ xs, ∀ j ∈ xs,
      -(x i+x j) ≤ 2*v i j ∧ 2*v i j ≤ x i+x j)
    (cols : ∀ t ∈ gramTerms, 0 ≤ t)
    (dual : h*h*(270450 - 10000*score) = total gramTerms id +
       total xs (fun i => d i*x i + total xs (fun j => c i j*v i j))) :
    1000*score < 27045 := by
  have residual := gramResidual xs d x a c v δ sym slack nn bounds psd
  rw [trace] at residual
  have gram := nonnegativeSum gramTerms id cols
  exact thetaBound hp (by grind) gram dual

#print axioms spectralMargin
#print axioms rankWitness
#print axioms exceptionalMass
#print axioms thirteenth
#print axioms gridBound
#print axioms thetaScore
end Quadric
