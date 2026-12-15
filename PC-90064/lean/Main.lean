import Std

/-!
PC-090064. Algebraic components of the fixed-window and reconstruction proof.
Theorems use only the ordered-ring interfaces supplied with Lean 4.35.
-/

open Lean.Grind

namespace PC90064

variable {R : Type} [CommRing R] [LE R] [LT R] [Std.IsLinearOrder R]
    [Std.LawfulOrderLT R] [OrderedRing R]

/-- Cancel a strictly positive multiplier in a nonnegativity test. -/
theorem cancelPositive {k x : R} (hk : 0 < k) (hx : 0 ≤ k*x) : 0 ≤ x := by
  by_cases h : 0 ≤ x
  · exact h
  · have w := OrderedRing.mul_lt_mul_of_pos_left (show x < 0 by grind) hk
    grind

/-- Elementary inequality behind the simultaneous basis change. -/
theorem twoTests {h k x y : R} (ph : 0 < h) (hk : h ≤ k)
    (a : 0 ≤ h*x + k*y) (b : 0 ≤ h*x - k*y) : 0 ≤ x+y := by
  by_cases hy : 0 ≤ y
  · have : 0 ≤ x := cancelPositive ph (by grind)
    grind
  · have t := OrderedRing.mul_le_mul_of_nonneg_right hk (show 0 ≤ -y by grind)
    exact cancelPositive ph (by grind)

/-- The closed bisector sector of slope p, including its boundaries. -/
def Sector (p x y : R) : Prop := 0 ≤ x ∧ -(p*x) ≤ y ∧ y ≤ p*x

/-- The block with rows (a,b), (c,d) sends the q-sector into the p-sector. -/
def MapsSector (p q a b c d : R) : Prop :=
  ∀ x y : R, Sector q x y → Sector p (a*x+b*y) (c*x+d*y)

def IsSign (s : R) : Prop := s = 1 ∨ s = -1

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem negSign {s : R} (hs : IsSign s) : IsSign (-s) := by
  unfold IsSign at *
  grind

theorem rayBound {p q a b c d s t : R} (hq : 0 ≤ q)
    (f : MapsSector p q a b c d) (hs : IsSign s) (ht : IsSign t) :
    0 ≤ p*(a+b*(s*q)) + t*(c+d*(s*q)) := by
  have g : Sector q 1 (s*q) := by
    unfold Sector
    unfold IsSign at hs
    have : (0 : R) ≤ 1 := OrderedRing.zero_le_one
    rcases hs with rfl | rfl <;> grind
  obtain ⟨_, hl, hu⟩ := f 1 (s*q) g
  unfold IsSign at ht
  rcases ht with rfl | rfl <;> grind

/-- Sum forward and transpose tests without committing to any particular sign. -/
theorem pairedRayBound {p q a b c d s t : R} (hp : 0 ≤ p) (hq : 0 ≤ q)
    (f : MapsSector p q a b c d) (g : MapsSector q p a c b d)
    (hs : IsSign s) (ht : IsSign t) :
    0 ≤ (p+q)*(a+s*t*d) + (1+p*q)*(s*b+t*c) := by
  have first := rayBound hq f hs ht
  have second := rayBound hp g ht hs
  grind

/-- Main sector lemma. This quantifies over every block and all four sign pairs.
The result is twice the corresponding entry in the two orthonormal bases.
The slopes may even include one degenerate sector, provided their sum is positive. -/
theorem simultaneousSector {p q a b c d : R}
    (hp : 0 ≤ p) (hq : 0 ≤ q) (hp' : p ≤ 1) (hq' : q ≤ 1)
    (hpq : 0 < p+q)
    (f : MapsSector p q a b c d) (g : MapsSector q p a c b d) :
    ∀ s t : R, IsSign s → IsSign t → 0 ≤ (a + s*b) + t*(c + s*d) := by
  intro s t hs ht
  have prod := OrderedRing.mul_nonneg (show 0 ≤ 1-p by grind) (show 0 ≤ 1-q by grind)
  have cmp : p+q ≤ 1+p*q := by grind
  have pos := pairedRayBound hp hq f g hs ht
  have mirror := pairedRayBound hp hq f g (negSign hs) (negSign ht)
  have neg : 0 ≤ (p+q)*(a+s*t*d) - (1+p*q)*(s*b+t*c) := by grind
  have h := twoTests hpq cmp pos neg
  grind


attribute [local instance] Semiring.natCast

/-- Sum over the prefix lengths 0,...,n-1, defined without a finite-set library. -/
def prefixSum (u : Nat → R) : Nat → R
  | 0 => 0
  | n+1 => prefixSum u n + u n

/-- F_j denotes the norm of the pointwise sum of absolute residuals.
C encodes B times the short-block square-root error. -/
theorem linearGrowth {F : Nat → R} {C : R}
    (initial : F 0 = 0) (step : ∀ n, F (n+1) ≤ F n + C) :
    ∀ n, F n ≤ (n : R)*C := by
  intro n
  induction n with
  | zero => grind
  | succ n ih =>
    have h := step n
    rw [Semiring.natCast_succ]
    grind

/-- Sum any affine per-position error bound. The factor 2 clears the denominator. -/
theorem sumAffine {P : Nat → R} {A D : R}
    (bound : ∀ i : Nat, P i ≤ A + ((i : R)+1)*D) :
    ∀ n : Nat, 2*prefixSum P n ≤ 2*(n : R)*A + (n : R)*((n : R)+1)*D := by
  intro n
  induction n with
  | zero =>
    rw [prefixSum]
    grind
  | succ n ih =>
    rw [prefixSum]
    have h := bound n
    rw [Semiring.natCast_succ]
    grind

/-- Quadratic extrapolation. The premise 'localError' is the Cauchy-Schwarz
estimate after summing each prefix layer. It is needed only for i < L. -/
theorem quadraticWindow {F G P : Nat → R} {B z ε K A tv : R} (L : Nat)
    (initial : F 0 = 0) (step : ∀ i, F (i+1) ≤ F i + B*z)
    (hz : z*z = ε) (hbz : 0 ≤ B*z)
    (gpos : ∀ j, 0 ≤ G j) (gstep : ∀ j, G j ≤ B*z)
    (localError : ∀ i, i < L → P i ≤ A*ε + F (i+1)*G (L-1-i))
    (tvError : 2*tv ≤ K*ε + prefixSum P L) :
    4*tv ≤ (2*K + 2*(L : R)*A + (L : R)*((L : R)+1)*B*B)*ε := by
  let U := fun i : Nat => if i < L then P i else A*ε + ((i : R)+1)*(B*B*ε)
  have same : ∀ n, n ≤ L → prefixSum U n = prefixSum P n := by
    intro n
    induction n with
    | zero => intro _; rfl
    | succ n ih =>
      intro hn
      have heq : U n = P n := ite_eq_left (by omega)
      rw [prefixSum, prefixSum, ih (by omega), heq]
  have bound : ∀ i : Nat, U i ≤ A*ε + ((i : R)+1)*(B*B*ε) := by
    intro i
    by_cases hi : i < L
    · have hbase := localError i hi
      have h1 := linearGrowth initial step (i+1)
      have h2 := OrderedRing.mul_le_mul_of_nonneg_right h1 (gpos (L-1-i))
      have np : 0 ≤ ((i+1 : Nat) : R) := OrderedRing.natCast_nonneg
      have h3 := OrderedRing.mul_le_mul_of_nonneg_left (gstep (L-1-i))
        (OrderedRing.mul_nonneg np hbz)
      have hu : U i = P i := ite_eq_left hi
      have he : ((i+1 : Nat) : R)*(B*z)*(B*z) = ((i : R)+1)*(B*B*ε) := by
        rw [← hz, Semiring.natCast_succ]
        grind
      grind
    · have hu : U i = A*ε + ((i : R)+1)*(B*B*ε) := ite_eq_right hi
      grind
  have res := sumAffine bound L
  rw [same L (by omega)] at res
  grind


section Incoming

variable {I J : Type}

/-- Finite bilinear pairing. Repeated indices are harmless in these identities. -/
def pairing (ids : List I) (f g : I → R) : R :=
  match ids with
  | [] => 0
  | i :: is => f i * g i + pairing is f g

/- If all two-by-two minors vanish, each column is aligned with any incoming
combination, including the sum defining z from all other labels. -/
omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem alignedCombination (L : I → J → R)
    (minor : ∀ i j s t, L i s * L j t = L i t * L j s)
    (v : J → R) (s : J) (i j : I) (ids : List J) :
    L i s * pairing ids (L j) v = pairing ids (L i) v * L j s := by
  induction ids with
  | nil => simp only [pairing]; grind
  | cons t ts ih =>
    simp only [pairing]
    have h := minor i j s t
    grind

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem factorPairing {f z v : I → R} (aligned : ∀ i j, f i*z j = z i*f j)
    (i : I) (ids : List I) :
    f i * pairing ids z v = z i * pairing ids f v := by
  induction ids with
  | nil => simp only [pairing]; grind
  | cons j js ih =>
    simp only [pairing]
    have h := aligned i j
    grind

/-- Rank-one factorization turns a nonnegative test into nonnegative coordinates.
This is the high-to-low step and also the final step for a high-to-high block. -/
theorem positiveAligned {f z v : I → R} {ids : List I}
    (aligned : ∀ i j, f i*z j = z i*f j) (zpos : ∀ i, 0 ≤ z i)
    (den : 0 < pairing ids z v) (test : 0 ≤ pairing ids f v) :
    ∀ i, 0 ≤ f i := by
  intro i
  have h := factorPairing (v := v) aligned i ids
  have hn := OrderedRing.mul_nonneg (zpos i) test
  exact cancelPositive den (by grind)

/-- A block between two higher-rank labels. Both alignments come from the
respective full incoming ranges, by alignedCombination and symmetry.
Only the scalar stationary cross-flux test is required. -/
theorem positiveCrossBlock (L : I → J → R)
    (is : List I) (js : List J) (z v : I → R) (w u : J → R)
    (left : ∀ s i j, L i s*z j = z i*L j s)
    (right : ∀ i s t, L i s*w t = w s*L i t)
    (zp : ∀ i, 0 ≤ z i) (wp : ∀ j, 0 ≤ w j)
    (dv : 0 < pairing is z v) (du : 0 < pairing js w u)
    (flux : 0 ≤ pairing is (fun i => pairing js (L i) u) v) :
    ∀ i s, 0 ≤ L i s := by
  have rows : ∀ i j, pairing js (L i) u * z j = z i * pairing js (L j) u := by
    intro i j
    clear flux du
    induction js with
    | nil => simp only [pairing]; grind
    | cons s ss ih =>
      simp only [pairing]
      have h := left s i j
      grind
  have rowPos := positiveAligned rows zp dv flux
  intro i
  exact positiveAligned (right i) wp du (rowPos i)

end Incoming


section Gram

variable {I J : Type}

/-- Symmetric pointwise bound, used in place of absolute values. -/
def Within (x b : R) : Prop := -b ≤ x ∧ x ≤ b

theorem withinMul {x y b c : R} (hx : Within x b) (hy : Within y c) :
    Within (x*y) (b*c) := by
  unfold Within at *
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ b+x by grind) (show 0 ≤ c+y by grind)
  have h2 := OrderedRing.mul_nonneg (show 0 ≤ b-x by grind) (show 0 ≤ c-y by grind)
  have h3 := OrderedRing.mul_nonneg (show 0 ≤ b+x by grind) (show 0 ≤ c-y by grind)
  have h4 := OrderedRing.mul_nonneg (show 0 ≤ b-x by grind) (show 0 ≤ c+y by grind)
  grind

/-- w is a pointwise majorant of the absolute coefficients. -/
def mass (ids : List I) (w : I → R) : R := pairing ids (fun _ => 1) w

theorem weightedError {r h f w : I → R} {ε : R}
    (entry : ∀ i, Within (r i - h i) ε)
    (coeff : ∀ i, Within (f i) (w i)) (ids : List I) :
    Within (pairing ids r f - pairing ids h f) (ε * mass ids w) := by
  induction ids with
  | nil =>
    simp only [mass, pairing]
    unfold Within
    grind
  | cons i is ih =>
    have term := withinMul (entry i) (coeff i)
    unfold Within at term ih ⊢
    unfold mass at ih ⊢
    simp only [pairing]
    grind

/-- Mixed Gram error, allowing unrelated lists and coefficients on the two sides.
A one-term list of weight one yields the basis-to-residual estimate. -/
theorem gramError {r h : I → J → R} {f w : I → R} {g u : J → R} {ε : R}
    (entry : ∀ i j, Within (r i j - h i j) ε)
    (cols : ∀ j, Within (g j) (u j)) (rows : ∀ i, Within (f i) (w i))
    (is : List I) (js : List J) :
    Within (pairing is (fun i => pairing js (r i) g) f -
            pairing is (fun i => pairing js (h i) g) f)
           (ε * mass js u * mass is w) :=
  weightedError (fun i => weightedError (entry i) cols js) rows is

/-- Taking identical lists and a target relation of zero squared mass proves
the squared-residual estimate. In the manuscript M is 1 + K. -/
theorem gramResidual {r h : I → I → R} {f w : I → R} {ε M : R} (is : List I)
    (entry : ∀ i j, Within (r i j - h i j) ε)
    (coeff : ∀ i, Within (f i) (w i)) (e0 : 0 ≤ ε)
    (m0 : 0 ≤ mass is w) (cap : mass is w ≤ M)
    (relation : pairing is (fun i => pairing is (h i) f) f = 0) :
    pairing is (fun i => pairing is (r i) f) f ≤ ε * M * M := by
  have upper := (gramError entry coeff coeff is is).2
  have c1 := OrderedRing.mul_le_mul_of_nonneg_right cap m0
  have c2 := OrderedRing.mul_le_mul_of_nonneg_left cap (show 0 ≤ M by grind)
  have c3 := OrderedRing.mul_le_mul_of_nonneg_left
    (show mass is w * mass is w ≤ M*M by grind) e0
  grind

end Gram


section Prefix

variable {X V : Type} [Add V] [Zero V]

/-- Expand using the growing reversed prefix u. The language of words is List X. -/
def reversedTerms (B : V → V → R) (T : V → V) (v : List X → V)
    (res : X → List X → V) (u : List X) : List X → R
  | [] => 0
  | a :: s => B (T (v u)) (res a s) + reversedTerms B T v res (a :: u) s

/- The prefix expansion for arbitrary words and abstract adjoint observations.
The assumptions are precisely the one-step vector recurrence, additivity,
T self-adjoint, and self-adjoint label maps. -/
omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem prefixExpansion (B : V → V → R) (T : V → V) (E : X → V → V)
    (v D : List X → V) (res : X → List X → V)
    (zero : D [] = 0)
    (step : ∀ a s, D (a :: s) = E a (T (D s)) + res a s)
    (word : ∀ a u, v (a :: u) = E a (T (v u)))
    (add : ∀ x y z, B x (y+z) = B x y + B x z)
    (null : ∀ x, B x 0 = 0)
    (adjT : ∀ x y, B x (T y) = B (T x) y)
    (adjE : ∀ a x y, B x (E a y) = B (E a x) y) :
    ∀ w u, B (T (v u)) (D w) = reversedTerms B T v res u w := by
  intro w
  induction w with
  | nil =>
    intro u
    rw [zero, null, reversedTerms]
  | cons a s ih =>
    intro u
    rw [step, add, adjE, adjT, ← word, ih, reversedTerms]
    grind

end Prefix

/-- A dimension sequence that grows strictly until it reaches the final rank
attains that rank after at most r-d increments beyond the one-letter span. -/
theorem basisDepth (rank : Nat → Nat) (r d : Nat)
    (one : rank 1 = d) (upper : ∀ j, rank j ≤ r)
    (mono : ∀ j, rank j ≤ rank (j+1))
    (grow : ∀ j, rank j < r → rank j < rank (j+1)) :
    rank (r-d+1) = r := by
  have lower : ∀ n, rank (n+1) = r ∨ d+n ≤ rank (n+1) := by
    intro n
    induction n with
    | zero => simp [one]
    | succ n ih =>
      have u := upper (n+1)
      have v := upper (n+1+1)
      have m := mono (n+1)
      by_cases h : rank (n+1) < r
      · have g := grow (n+1) h
        omega
      · omega
  have l := lower (r-d)
  have u := upper (r-d+1)
  omega


/-- First extrapolation estimate using the total residual and marginal error. -/
theorem linearWindow {F : Nat → R} {B z ε K tv : R} (L : Nat)
    (initial : F 0 = 0) (step : ∀ i, F (i+1) ≤ F i + B*z)
    (tvError : 2*tv ≤ K*ε + F L) :
    2*tv ≤ K*ε + (L : R)*B*z := by
  have h := linearGrowth initial step L
  grind

section Support

variable {I X : Type}

theorem pairingNonneg {f g : I → R} (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i)
    (ids : List I) : 0 ≤ pairing ids f g := by
  induction ids with
  | nil => simp only [pairing]; grind
  | cons i is ih =>
    have h := OrderedRing.mul_nonneg (hf i) (hg i)
    rw [pairing]
    grind

/-- A zero weighted sum of a nonnegative function vanishes on every other
function supported within its support. The new function may have any signs. -/
theorem zeroPairing {f g h : I → R} (hf : ∀ i, 0 ≤ f i) (hg : ∀ i, 0 ≤ g i)
    (sub : ∀ i, g i = 0 → h i = 0) (ids : List I)
    (zero : pairing ids f g = 0) : pairing ids f h = 0 := by
  induction ids with
  | nil => rfl
  | cons i is ih =>
    rw [pairing] at zero ⊢
    have fi := hf i
    have gi := hg i
    have p := OrderedRing.mul_nonneg fi gi
    have q := pairingNonneg hf hg is
    have tail := ih (by grind)
    by_cases z : g i = 0
    · have hi := sub i z
      grind
    · by_cases x : f i = 0
      · grind
      · have hpos := OrderedRing.mul_pos (show 0 < f i by grind) (show 0 < g i by grind)
        grind

/-- All coordinates of the stationary vector are strictly positive if
nonnegative sampled dynamics fixes it and masked words detect every coordinate.
Spanning of the word vectors implies the last hypothesis. -/
theorem strictSupport (ids : List I) (T : I → I → R) (mask : X → I → R)
    (v : I → R) (V : List X → I → R)
    (tp : ∀ i j, 0 ≤ T i j) (vp : ∀ i, 0 ≤ v i)
    (fixed : ∀ i, pairing ids (T i) v = v i)
    (empty : ∀ i, V [] i = v i)
    (step : ∀ a w i, V (a :: w) i = mask a i * pairing ids (T i) (V w))
    (detect : ∀ i, ∃ w, V w i ≠ 0) :
    ∀ i, 0 < v i := by
  have supported : ∀ w i, v i = 0 → V w i = 0 := by
    intro w
    induction w with
    | nil =>
      intro i h
      rw [empty, h]
    | cons a w ih =>
      intro i h
      have van := zeroPairing (tp i) vp ih ids ((fixed i).trans h)
      rw [step, van]
      grind
  intro i
  obtain ⟨w, hw⟩ := detect i
  have nh : v i ≠ 0 := fun z => hw (supported w i z)
  have nv := vp i
  grind

end Support


section Generator

variable {K : Type} [Field K] [LE K] [LT K] [Std.IsLinearOrder K]
    [Std.LawfulOrderLT K] [OrderedRing K]
variable {I : Type}

/-- Symmetric-to-row-generator diagonal similarity. -/
def rates (A : I → I → K) (v : I → K) (i j : I) : K := A i j * v j / v i

theorem rateScaling (A : I → I → K) (v : I → K) (vp : ∀ i, 0 < v i)
    (i j : I) : v i * rates A v i j = A i j * v j := by
  have pos := vp i
  have inv := Field.mul_inv_cancel (show v i ≠ 0 by grind)
  rw [rates, Field.div_eq_mul_inv]
  grind

theorem scaleRow (A : I → I → K) (v : I → K) (vp : ∀ i, 0 < v i)
    (i : I) (ids : List I) :
    v i * mass ids (rates A v i) = pairing ids (A i) v := by
  induction ids with
  | nil => simp only [mass, pairing]; grind
  | cons j js ih =>
    have h := rateScaling A v vp i j
    unfold mass at ih ⊢
    simp only [pairing]
    grind

/-- The canonical generator has row sum zero, nonnegative off-diagonal rates
and detailed balance with weights v_i². Completeness of the index list is
required for interpreting the given pairings as sums over all states. -/
theorem detailedBalance (A : I → I → K) (v : I → K) (vp : ∀ i, 0 < v i)
    (ids : List I) (symm : ∀ i j, A i j = A j i)
    (offDiag : ∀ i j, i ≠ j → 0 ≤ A i j)
    (null : ∀ i, pairing ids (A i) v = 0) :
    (∀ i, mass ids (rates A v i) = 0) ∧
    (∀ i j, i ≠ j → 0 ≤ rates A v i j) ∧
    (∀ i j, v i * v i * rates A v i j = v j * v j * rates A v j i) := by
  constructor
  · intro i
    have h := scaleRow A v vp i ids
    rw [null] at h
    have pos := vp i
    have inv := Field.mul_inv_cancel (show v i ≠ 0 by grind)
    grind
  constructor
  · intro i j distinct
    have h := rateScaling A v vp i j
    have pj := vp j
    apply cancelPositive (vp i)
    rw [h]
    exact OrderedRing.mul_nonneg (offDiag i j distinct) (by grind)
  · intro i j
    have h := rateScaling A v vp i j
    have k := rateScaling A v vp j i
    have eq := symm i j
    grind

end Generator


section OneLetter

variable {I : Type}

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem offMinor (H : I → I → R) (f : I → R) (i : I)
    (off : ∀ j, i ≠ j → H i j = 0)
    (ids : List I) (absent : i ∉ ids) : pairing ids (H i) f = 0 := by
  induction ids with
  | nil => rfl
  | cons j js ih =>
    have ne : i ≠ j := fun eq => absent (List.mem_cons.mpr (Or.inl eq))
    have rest : i ∉ js := fun h => absent (List.mem_cons.mpr (Or.inr h))
    rw [pairing, off j ne, ih rest]
    grind

omit [LE R] [LT R] [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R] in
theorem onMinor (H : I → I → R) (f : I → R) (i : I)
    (off : ∀ j, i ≠ j → H i j = 0)
    (ids : List I) (distinct : ids.Nodup) (inside : i ∈ ids) :
    pairing ids (H i) f = H i i * f i := by
  induction ids with
  | nil => simp at inside
  | cons j js ih =>
    obtain ⟨fresh, tail⟩ := List.nodup_cons.mp distinct
    by_cases h : i = j
    · subst j
      rw [pairing, offMinor H f i off js fresh]
      grind
    · have mem : i ∈ js := (List.mem_cons.mp inside).resolve_left h
      rw [pairing, off j h, ih tail mem]
      grind

/-- The one-letter minor suffices. There is no condition on the common empty row. -/
theorem oneLetterIndependent (H : I → I → R) (f : I → R)
    (ids : List I) (distinct : ids.Nodup)
    (off : ∀ i j, i ≠ j → H i j = 0)
    (diag : ∀ i, i ∈ ids → 0 < H i i)
    (relation : ∀ i, i ∈ ids → pairing ids (H i) f = 0) :
    ∀ i, i ∈ ids → f i = 0 := by
  intro i mem
  have h := relation i mem
  rw [onMinor H f i (off i) ids distinct mem] at h
  have lo : 0 ≤ f i := cancelPositive (diag i mem) (by grind)
  have hi : 0 ≤ -f i := cancelPositive (diag i mem) (by grind)
  grind

end OneLetter

end PC90064
#print axioms PC90064.cancelPositive
#print axioms PC90064.twoTests
#print axioms PC90064.negSign
#print axioms PC90064.rayBound
#print axioms PC90064.pairedRayBound
#print axioms PC90064.simultaneousSector
#print axioms PC90064.linearGrowth
#print axioms PC90064.sumAffine
#print axioms PC90064.quadraticWindow
#print axioms PC90064.alignedCombination
#print axioms PC90064.factorPairing
#print axioms PC90064.positiveAligned
#print axioms PC90064.positiveCrossBlock
#print axioms PC90064.withinMul
#print axioms PC90064.weightedError
#print axioms PC90064.gramError
#print axioms PC90064.gramResidual
#print axioms PC90064.prefixExpansion
#print axioms PC90064.basisDepth
#print axioms PC90064.linearWindow
#print axioms PC90064.pairingNonneg
#print axioms PC90064.zeroPairing
#print axioms PC90064.strictSupport
#print axioms PC90064.rateScaling
#print axioms PC90064.scaleRow
#print axioms PC90064.detailedBalance
#print axioms PC90064.offMinor
#print axioms PC90064.onMinor
#print axioms PC90064.oneLetterIndependent
