/-
PC-090058.  Auxiliary formal proof of the scalar stability and qubit estimates.
Lean 4.35.0, standard library only.  All algebra is valid over any linearly
ordered commutative ring.  Quotients are written in cleared form and roots
are represented by their nonnegative value and its defining equation.
-/
import Std
open Lean Grind
namespace PC90058
set_option maxHeartbeats 2500000
set_option maxRecDepth 8000

variable {F : Type} [CommRing F] [LE F] [LT F]
  [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F]

theorem cancelPosLe {a b c : F} (hc : 0 < c) (h : a*c ≤ b*c) : a ≤ b := by
  apply Classical.byContradiction
  intro h'
  have bad := OrderedRing.mul_lt_mul_of_pos_right (show b < a by grind) hc
  grind

theorem sqStrict {a b : F} (ha : 0 ≤ a) (hab : a < b) : a^2 < b^2 := by
  have h := OrderedRing.mul_pos (show 0 < b-a by grind) (show 0 < b+a by grind)
  grind

theorem rootCompare {a b : F} (hb : 0 ≤ b) (h : a^2 ≤ b^2) : a ≤ b := by
  apply Classical.byContradiction
  intro h'
  have hsq := sqStrict hb (show b < a by grind)
  grind

-- T is trace distance, t=t₀, u=tanh(h/8), e=δ/u.
-- Q ≥ 1−Tu is the previously proved scalar envelope, here an explicit input.
theorem deficit (T t u Q e : F) (hu : 0 < u)
    (hQ : 1-T*u ≤ Q) (he : e*u = Q-(1-t*u)) : t-T ≤ e := by
  apply cancelPosLe hu
  grind

-- a=t₀−d, x=p−p₀, y=q−q₀ and z=sinh(w).
-- The two signed weight deviations satisfy z(x+y)^2=za^2+2a.
theorem weightIdentity (a x y z : F) (hz : 0 < z)
    (hyp : (1+a*z)^2 - ((x+y)*z)^2 = 1) :
    (x+y)^2*z = a^2*z + 2*a := by
  have h : ((x+y)^2*z)*z = (a^2*z+2*a)*z := by grind
  have h₁ := cancelPosLe hz (show ((x+y)^2*z)*z ≤ (a^2*z+2*a)*z by grind)
  have h₂ := cancelPosLe hz (show (a^2*z+2*a)*z ≤ ((x+y)^2*z)*z by grind)
  grind

theorem weightCost (a e x y z X Y R : F)
    (ha : 0 ≤ a) (hae : a ≤ e) (hz : 0 < z)
    (hxy : x-y = -a) (hyp : (1+a*z)^2 - ((x+y)*z)^2 = 1)
    (hX : X = x ∨ X = -x) (hY : Y = y ∨ Y = -y)
    (hR : 0 ≤ R) (hRsq : R^2*z = e^2*z+2*e) :
    X+Y ≤ R := by
  have hid := weightIdentity a x y z hz hyp
  have ha2 : a^2 ≤ e^2 := by
    have := OrderedRing.mul_nonneg (show 0 ≤ e-a by grind) (show 0 ≤ e+a by grind)
    grind
  have hz' : 0 ≤ z := by grind
  have hz2 := OrderedRing.mul_le_mul_of_nonneg_right ha2 hz'
  have hplus : (x+y)^2 ≤ R^2 := by
    apply cancelPosLe hz
    grind
  have hminus : (x-y)^2 ≤ R^2 := by
    rw [hxy]
    have he : a^2 ≤ R^2 := by
      apply cancelPosLe hz
      grind
    grind
  apply rootCompare hR
  rcases hX with rfl | rfl <;> rcases hY with rfl | rfl <;> grind

-- E is the sum of the two projection errors, namely 1−T/d.
theorem errorBudget (T d t e E : F) (hd : 0 < d) (hT : 0 ≤ T)
    (hdt : d ≤ t) (hgap : t-T ≤ e) (hE : E*d = d-T) :
    E*t ≤ e := by
  have hmul := OrderedRing.mul_le_mul_of_nonneg_left hdt hT
  have h1 : E*t ≤ t-T := by
    apply cancelPosLe hd
    have h2 : E*t*d=(d-T)*t := by
      rw [← hE]
      grind
    grind
  grind

theorem componentCost (t e E u v S : F)
    (ht : 0 < t) (hE : E*t ≤ e) (huv : u^2+v^2=E)
    (hS : 0 ≤ S) (hSsq : S^2*t=2*e) :
    u+v ≤ S := by
  have h := OrderedRing.sq_nonneg (a := u-v)
  have h1 : (u+v)^2 ≤ 2*E := by grind
  have h2 := OrderedRing.mul_le_mul_of_nonneg_right h1 (show 0 ≤ t by grind)
  apply rootCompare hS
  apply cancelPosLe ht
  grind

/-- Scalar conclusion of (6). The distance estimate and the quantum inputs
are hypotheses. Both square-root terms are derived from the deficit. -/
theorem stability (T d t z Q k e x y X Y E u v R S cost : F)
    (hk : 0 < k) (hQ : 1-T*k ≤ Q) (he : e*k = Q-(1-t*k))
    (hT : 0 < T) (hTd : T ≤ d) (hdt : d ≤ t) (hz : 0 < z)
    (hxy : x-y = -(t-d)) (hyp : (1+(t-d)*z)^2 - ((x+y)*z)^2 = 1)
    (hX : X=x ∨ X = -x) (hY : Y=y ∨ Y = -y)
    (hE : E*d = d-T) (huv : u^2+v^2=E)
    (hR : 0 ≤ R) (hRsq : R^2*z=e^2*z+2*e)
    (hS : 0 ≤ S) (hSsq : S^2*t=2*e)
    (hc : cost ≤ X+Y+u+v) : cost ≤ R+S := by
  have hgap := deficit T t k Q e hk hQ he
  have hw := weightCost (t-d) e x y z X Y R (by grind) (by grind)
    hz hxy hyp hX hY hR hRsq
  have herr := errorBudget T d t e E (by grind) (by grind) hdt hgap hE
  have hcomp := componentCost t e E u v S (by grind) herr huv hS hSsq
  grind


/- The qubit supplement. The positive denominator is the square root of
   den2. The reduced slope equals the derivative multiplied by its cube. -/
def num (x y t : F) := 1+x-(1-y)*(x^2+t)
def den2 (x y t : F) := 1+2*x+y*(x^2+t)
def slope (x y t : F) := t-(1-y)*(x+3*x^2+y*x^3+y*t*x)

omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
theorem derivativeNumerator (x y t : F) :
    (1-2*(1-y)*x)*den2 x y t - num x y t*(1+y*x) = slope x y t := by
  unfold den2 num slope
  grind

theorem slopeDecreasing (x v y t : F) (hx : 0 ≤ x) (hv : x < v)
    (hy : 0 ≤ y) (hy1 : y < 1) (ht : 0 ≤ t) :
    slope v y t < slope x y t := by
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ v by grind) hx
  have h2 := OrderedRing.sq_nonneg (a := v)
  have h3 := OrderedRing.sq_nonneg (a := x)
  have h4 := OrderedRing.mul_nonneg hy ht
  have h5 := OrderedRing.mul_nonneg hy (show 0 ≤ v^2+v*x+x^2 by grind)
  have h6 : 0 < 1+3*(x+v)+y*(v^2+v*x+x^2)+y*t := by grind
  have h7 := OrderedRing.mul_pos (show 0 < 1-y by grind) (show 0 < v-x by grind)
  have h8 := OrderedRing.mul_pos h7 h6
  unfold slope
  grind

def bracket (D k : F) := D^2+(2*D-D^2)*k+(1-D^2)*k^2
def firstNumerator (D k : F) := D*(D+k)-k^2*(D^2-1)
def secondSquareNumerator (D k : F) := D^2-k*(D^2-1)

omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
theorem branchFactor (D k : F) :
    firstNumerator D k ^ 2 - secondSquareNumerator D k * (D+k)^2
      = (D^2-1)*k*(1-k)*bracket D k := by
  unfold firstNumerator secondSquareNumerator bracket
  grind

theorem lowWidthBracket (D k : F) (hd : 1 < D)
    (hk : 0 < k) (hk' : k < 1) (h : 0 ≤ 1+2*D-D^2) :
    0 < bracket D k := by
  have h1 : 0 < D^2-1 := by
    have := sqStrict (a:=1) (b:=D) (by grind) hd
    grind
  have h2 := OrderedRing.mul_pos (show 0 < 1-k by grind) (show 0 < D^2 by grind)
  have h3 := OrderedRing.mul_nonneg (show 0 ≤ k by grind) h
  have h4 := OrderedRing.mul_pos (OrderedRing.mul_pos h1 hk) (show 0 < 1-k by grind)
  unfold bracket
  grind

theorem highWidthDecreasing (D a b : F) (hd : 1 < D)
    (ha : 0 ≤ a) (hab : a < b) (h : 1+2*D-D^2 < 0) :
    bracket D b < bracket D a := by
  have h1 := OrderedRing.mul_pos (show 0 < b-a by grind) (show 0 < D^2-2*D by grind)
  have h2 := sqStrict ha hab
  have h3 := OrderedRing.mul_pos (show 0 < b^2-a^2 by grind) (show 0 < D^2-1 by grind)
  unfold bracket
  grind

-- The signs of the two actual nonnegative branches follow from the
-- factorization, without assuming a choice of square-root operation.
theorem branchChoice (D k U V : F)
    (hd : 1 < D) (hk : 0 < k) (hk' : k < 1)
    (hu : 0 ≤ U) (hv : 0 ≤ V)
    (hU : U*(D*(D+k))=firstNumerator D k)
    (hV : V^2*D^2=secondSquareNumerator D k) :
    (0 < bracket D k → V < U) ∧ (bracket D k < 0 → U < V) ∧
    (bracket D k = 0 → U=V) := by
  have h0 := branchFactor D k
  have h1 : (U^2-V^2)*(D*(D+k))^2 = (D^2-1)*k*(1-k)*bracket D k := by
    rw [← h0, ← hU, ← hV]
    grind
  have h2 := OrderedRing.mul_pos
    (OrderedRing.mul_pos (show 0 < D^2-1 by
      have := sqStrict (a:=1) (b:=D) (by grind) hd
      grind) hk) (show 0 < 1-k by grind)
  have hd' := OrderedRing.mul_pos (show 0 < D by grind) (show 0 < D+k by grind)
  have h3 : 0 < (D*(D+k))^2 := by
    have := OrderedRing.mul_pos hd' hd'
    grind
  constructor
  · intro hp
    have hp' := OrderedRing.mul_pos h2 hp
    apply Classical.byContradiction
    intro hn
    have hvu : 0 ≤ V-U := by grind
    have hsq := OrderedRing.mul_nonneg hvu (show 0 ≤ V+U by grind)
    have hh := OrderedRing.mul_nonneg (show 0 ≤ V^2-U^2 by grind)
      (show 0 ≤ (D*(D+k))^2 by grind)
    grind
  constructor
  · intro hp
    have hp' := OrderedRing.mul_pos h2 (show 0 < -bracket D k by grind)
    apply Classical.byContradiction
    intro hn
    have huv : 0 ≤ U-V := by grind
    have hsq := OrderedRing.mul_nonneg huv (show 0 ≤ U+V by grind)
    have hh := OrderedRing.mul_nonneg (show 0 ≤ U^2-V^2 by grind)
      (show 0 ≤ (D*(D+k))^2 by grind)
    grind
  · intro hp
    have hsq : U^2=V^2 := by
      have h4 : U^2*(D*(D+k))^2=V^2*(D*(D+k))^2 := by grind
      have := cancelPosLe h3 (show U^2*(D*(D+k))^2 ≤ V^2*(D*(D+k))^2 by grind)
      have := cancelPosLe h3 (show V^2*(D*(D+k))^2 ≤ U^2*(D*(D+k))^2 by grind)
      grind
    have := rootCompare hu (show V^2 ≤ U^2 by grind)
    have := rootCompare hv (show U^2 ≤ V^2 by grind)
    grind


/- An algebraic argument for the minimum over the qubit interval.
   Here d and w stand for the positive square roots of the two denominators. -/
def cross (u v y t : F) := 1+u+v+y*(u*v+t)

theorem cancelPosLt {a b c : F} (hc : 0 < c) (h : a*c < b*c) : a < b := by
  apply Classical.byContradiction
  intro h'
  have bad := OrderedRing.mul_le_mul_of_nonneg_right (show b ≤ a by grind)
    (show 0 ≤ c by grind)
  grind

theorem crossBound (u v y t d w : F)
    (hu : 0 ≤ u) (hv : 0 ≤ v) (hne : u ≠ v)
    (hy : 0 ≤ y) (hy1 : y < 1) (ht : 0 ≤ t)
    (hd : 0 < d) (hw : 0 < w) (hd2 : d^2=den2 u y t) (hw2 : w^2=den2 v y t) :
    cross u v y t - d*w < (1-y)*(v-u)^2 := by
  have hp := OrderedRing.mul_pos hd hw
  have huv := OrderedRing.mul_nonneg hu hv
  have hyuv := OrderedRing.mul_nonneg hy (show 0 ≤ u*v+t by grind)
  have hcross : 1 < cross u v y t + d*w := by unfold cross; grind
  have hid : (cross u v y t)^2 - den2 u y t * den2 v y t
      = (1-y-y^2*t)*(v-u)^2 := by
    unfold cross den2
    grind
  have hraw : (cross u v y t - d*w)*(cross u v y t + d*w)
      = (1-y-y^2*t)*(v-u)^2 := by
    rw [← hid, ← hd2, ← hw2]
    grind
  have hs : 0 < (v-u)^2 := by
    by_cases h : v < u
    · have := OrderedRing.mul_pos (show 0 < u-v by grind) (show 0 < u-v by grind)
      grind
    · have := OrderedRing.mul_pos (show 0 < v-u by grind) (show 0 < v-u by grind)
      grind
  have hs' := OrderedRing.mul_pos (show 0 < 1-y by grind) hs
  have hplus := OrderedRing.mul_lt_mul_of_pos_left hcross hs'
  have hminus := OrderedRing.mul_nonneg
    (OrderedRing.mul_nonneg (OrderedRing.sq_nonneg (a:=y)) ht) (show 0 ≤ (v-u)^2 by grind)
  apply cancelPosLt (show 0 < cross u v y t + d*w by grind)
  grind

theorem numeratorBounds (u y t : F) (hu : 0 ≤ u) (hu' : u ≤ 1)
    (hy : 0 < y) (ht : 0 < t) (ht' : t ≤ 1) :
    0 < num u y t ∧ num u y t ≤ den2 u y t := by
  have h := OrderedRing.mul_nonneg hu (show 0 ≤ 1-u by grind)
  have hsq := OrderedRing.sq_nonneg (a:=u)
  have h' := OrderedRing.mul_pos hy (show 0 < u^2+t by grind)
  unfold num den2
  grind

theorem strictlySmaller (u v y t d w : F)
    (hu : 0 ≤ u) (hu' : u ≤ 1) (hv : 0 ≤ v) (hne : u ≠ v)
    (hy : 0 < y) (hy1 : y < 1) (ht : 0 < t) (ht' : t ≤ 1)
    (hd : 0 < d) (hw : 0 < w) (hd2 : d^2=den2 u y t) (hw2 : w^2=den2 v y t)
    (hs : (v-u)*slope u y t ≤ 0) :
    num v y t * d < num u y t * w := by
  have hid : num v y t * den2 u y t - num u y t * w*d
      = (v-u)*slope u y t - (1-y)*(v-u)^2*den2 u y t
        + num u y t * (cross u v y t - d*w) := by
    unfold num den2 slope cross
    grind
  have h1 := crossBound u v y t d w hu hv hne (by grind) hy1 (by grind) hd hw hd2 hw2
  have h2 := numeratorBounds u y t hu hu' hy ht ht'
  have h3 := OrderedRing.mul_lt_mul_of_pos_left h1 h2.1
  have h4 := OrderedRing.mul_nonneg (show 0 ≤ 1-y by grind)
    (OrderedRing.sq_nonneg (a:=v-u))
  have h5 := OrderedRing.mul_le_mul_of_nonneg_left h2.2 h4
  apply cancelPosLt hd
  rw [← hd2] at hid
  rw [← hd2] at h5
  grind

/-- The ratio at every interior point exceeds at least one endpoint ratio.
This compares positive-root expressions by cross multiplication. It uses
only elementary algebra, without a differentiation or mean-value axiom. -/
theorem noInteriorMinimum (a x b y t l d r : F)
    (ha : 0 ≤ a) (hax : a < x) (hxb : x < b) (hb : b ≤ 1)
    (hy : 0 < y) (hy1 : y < 1) (ht : 0 < t) (ht' : t ≤ 1)
    (hl : 0 < l) (hd : 0 < d) (hr : 0 < r)
    (hl2 : l^2=den2 a y t) (hd2 : d^2=den2 x y t) (hr2 : r^2=den2 b y t) :
    num a y t * d < num x y t * l ∨ num b y t * d < num x y t * r := by
  by_cases h : 0 ≤ slope x y t
  · have h1 := OrderedRing.mul_nonneg (show 0 ≤ x-a by grind) h
    exact Or.inl (strictlySmaller x a y t d l (by grind) (by grind) ha (by grind)
      hy hy1 ht ht' hd hl hd2 hl2 (by grind))
  · have h1 := OrderedRing.mul_nonneg (show 0 ≤ b-x by grind)
      (show 0 ≤ -slope x y t by grind)
    exact Or.inr (strictlySmaller x b y t d r (by grind) (by grind) (by grind) (by grind)
      hy hy1 ht ht' hd hr hd2 hr2 (by grind))


/- Sharpness of the secant estimate and balance. -/

-- Sum the three classical overlap terms, taking A=a^s and B=b^s.
omit [LE F] [LT F] [Std.IsLinearOrder F] [Std.LawfulOrderLT F] [OrderedRing F] in
theorem threePointSharpness (a b A B L R q d u : F)
    (hd : q*(b-1)=d) (hd' : (1-q)*(1-a)=d)
    (hL : (1-a)*L=1-A) (hR : (b-1)*R=B-1) :
    1-(u*q*B+u*(1-q)*A+(1-u)) = (u*d)*(L-R) := by
  have h1 : d*L=(1-q)*(1-A) := by
    rw [← hd', ← hL]
    grind
  have h2 : d*R=q*(B-1) := by
    rw [← hd, ← hR]
    grind
  have h3 : d*(L-R)=(1-q)*(1-A)-q*(B-1) := by grind
  calc
    _ = u*((1-q)*(1-A)-q*(B-1)) := by grind
    _ = _ := by rw [← h3]; grind

-- r=exp(h/4)>1, hence k=(r−1)/(r+1), t=(r²−1)/(r²+1).
theorem balancedIdentity (r k t s : F)
    (hr : 1 < r) (hk : k*(r+1)=r-1) (ht : t*(r^2+1)=r^2-1)
    (hs : s*(r^2+1)=2*r) :
    0 < k ∧ 1-t*k=s := by
  have hp := OrderedRing.sq_nonneg (a:=r)
  have h0 : 0 < r+1 := by grind
  have h1 : 0 < r^2+1 := by grind
  have h2 : 0 < k := by apply cancelPosLt h0; grind
  have h3 : t*k*(r^2+1)=(r-1)^2 := by
    calc
      _ = k*(t*(r^2+1)) := by grind
      _ = k*(r+1)*(r-1) := by rw [ht]; grind
      _ = _ := by rw [hk]; grind
  have h4 : (1-t*k)*(r^2+1)=s*(r^2+1) := by grind
  have := cancelPosLe h1 (show (1-t*k)*(r^2+1) ≤ s*(r^2+1) by grind)
  have := cancelPosLe h1 (show s*(r^2+1) ≤ (1-t*k)*(r^2+1) by grind)
  grind

theorem envelopeAndRigidity (T t C k Q : F)
    (hT : 0 < T) (ht : T ≤ t) (hk : 0 < k)
    (hsec : 1-Q ≤ T*C) (hopt : C ≤ k) :
    1-T*k ≤ Q ∧ 1-t*k ≤ Q ∧
    (Q=1-t*k → T=t ∧ C=k ∧ 1-Q=T*C) ∧
    (T<t → 1-t*k < Q) := by
  have h1 := OrderedRing.mul_le_mul_of_nonneg_left hopt (show 0 ≤ T by grind)
  have h2 := OrderedRing.mul_le_mul_of_nonneg_right ht (show 0 ≤ k by grind)
  have h3 : T<t → 1-t*k<Q := by
    intro h
    have := OrderedRing.mul_lt_mul_of_pos_right h hk
    grind
  have h4 : C<k → 1-t*k<Q := by
    intro h
    have := OrderedRing.mul_lt_mul_of_pos_left h hT
    grind
  grind

-- A nonasymptotic version of the exponent obstruction.
-- c=cosh(imbalance/2), z=sinh(w), m=cosh(w/2), D=sum of distances.
-- The qubit lower example has D*z ≥ |sinh(imbalance)| and
-- δ*m ≤ c−1. This proves D² ≥ 8mδ/z² for every such example.
theorem exponentObstruction (c z m δ D : F)
    (hc : 1 ≤ c) (hδ : δ*m ≤ c-1)
    (hD : 4*(c^2-1)*c^2 ≤ (D*z)^2) :
    8*m*δ ≤ D^2*z^2 := by
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ c-1 by grind)
    (show 0 ≤ c+1 by grind)
  have h2 : 0 ≤ c^2-1 := by grind
  have h3 := OrderedRing.mul_nonneg h2 h2
  have h4 := OrderedRing.sq_nonneg (a:=c-1)
  grind

-- Algebraic part of the folded tilt comparison from Section 3.
-- p is the probability of the larger point, so 0 ≤ 2p ≤ 1.
variable [DecidableLE F]

def folded (v u p : F) :=
  if u ≤ 1-v then u*((1-v)+(2*v-1)*p) else (1-v)*(u+(1-2*u)*p)

theorem foldedProbabilityMono (v u p r : F)
    (hv : 1 ≤ 2*v) (hv' : v < 1) (hu : 0 ≤ u) (hu' : 2*u ≤ 1)
    (hpr : p ≤ r) : folded v u p ≤ folded v u r := by
  have h1 := OrderedRing.mul_nonneg hu (show 0 ≤ 2*v-1 by grind)
  have h2 := OrderedRing.mul_nonneg (show 0 ≤ 1-v by grind)
    (show 0 ≤ 1-2*u by grind)
  have h3 := OrderedRing.mul_le_mul_of_nonneg_left hpr h1
  have h4 := OrderedRing.mul_le_mul_of_nonneg_left hpr h2
  unfold folded
  split <;> grind

theorem foldedPointStrict (v u w p : F)
    (hv : 1 ≤ 2*v) (hv' : v < 1) (huw : u < w) (hp : 0 ≤ p) (hp' : 2*p < 1) :
    folded v u p < folded v w p := by
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ 2*v-1 by grind) hp
  have h2 : 0 < (1-v)+(2*v-1)*p := by grind
  have h3 := OrderedRing.mul_pos (show 0 < 1-v by grind) (show 0 < 1-2*p by grind)
  have h4 := OrderedRing.mul_lt_mul_of_pos_right huw h2
  have h5 := OrderedRing.mul_lt_mul_of_pos_right huw h3
  unfold folded
  split
  · rename_i hu
    split
    · grind
    · rename_i hw
      have h6 := OrderedRing.mul_le_mul_of_nonneg_right hu (show 0 ≤ (1-v)+(2*v-1)*p by grind)
      have h7 := OrderedRing.mul_lt_mul_of_pos_right (show 1-v < w by grind) h3
      grind
  · split <;> grind

theorem foldedComparison (v u w p r : F)
    (hv : 1 ≤ 2*v) (hv' : v < 1) (hu : 0 ≤ u) (huw : u < w) (hw : 2*w ≤ 1)
    (hp : 0 ≤ p) (hp' : 2*p < 1) (hpr : p ≤ r) :
    folded v u p < folded v w r := by
  have h1 := foldedPointStrict v u w p hv hv' huw hp hp'
  have h2 := foldedProbabilityMono v w p r hv hv' (by grind) hw hpr
  grind


-- The reflected kernel and strict covariance integrand used in (3).
def kernel (v u : F) := (if u ≤ v then u else v) - v*u

theorem reflectedKernel (v u : F) (hv : 1 ≤ 2*v) (hv' : v < 1)
    (hu : 0 ≤ u) (hu' : 2*u ≤ 1) :
    0 ≤ kernel (1-v) u - kernel v u ∧
    kernel (1-v) u - kernel v u = kernel v (1-u) - kernel (1-v) (1-u) := by
  have h1 := OrderedRing.mul_nonneg hu (show 0 ≤ 2*v-1 by grind)
  have h2 := OrderedRing.mul_nonneg (show 0 ≤ 1-v by grind)
    (show 0 ≤ 1-2*u by grind)
  unfold kernel
  grind

theorem covarianceIntegrand (v u w p r L R : F)
    (hv : 1 ≤ 2*v) (hv' : v < 1) (hu : 0 ≤ u) (huw : u < w) (hw : 2*w ≤ 1)
    (hp : 0 ≤ p) (hp' : 2*p < 1) (hpr : p ≤ r) (hl : R < L) :
    (folded v u p - folded v w r)*(L-R) < 0 := by
  have h1 := foldedComparison v u w p r hv hv' hu huw hw hp hp' hpr
  have h2 := OrderedRing.mul_pos (show 0 < folded v w r - folded v u p by grind)
    (show 0 < L-R by grind)
  grind

-- Algebraic reduction of the qubit expression. C = cosh w, y = sech²(w/2).
omit [DecidableLE F] in
theorem blochReduction (ξ η x t C y : F)
    (hx : 2*x=ξ+η) (ht : 4*t=2*(C+1)*(ξ*η)-(ξ+η)^2)
    (hy : y*(C+1)=2) :
    ξ*η=y*(x^2+t) ∧
    den2 x y t=1+ξ+η+ξ*η ∧
    2*num x y t=2+ξ+η-(C-1)*(ξ*η) := by
  have h1 : 4*y*t=4*(ξ*η)-4*y*x^2 := by
    calc
      _ = y*(4*t) := by grind
      _ = y*(2*(C+1)*(ξ*η)-(ξ+η)^2) := by rw [ht]
      _ = 2*(y*(C+1))*(ξ*η)-y*(2*x)^2 := by rw [hx]; grind
      _ = _ := by rw [hy]; grind
  have h2 : ξ*η=y*(x^2+t) := by grind
  unfold num den2
  grind

omit [DecidableLE F] in
theorem threshold (D r : F) (hD : 1 < D) (hr : 0 < r) (hr2 : r^2=2) :
    (0 ≤ 1+2*D-D^2 ↔ D ≤ 1+r) := by
  constructor
  · intro h
    have := rootCompare (show 0 ≤ r by grind) (show (D-1)^2 ≤ r^2 by grind)
    grind
  · intro h
    have := OrderedRing.mul_nonneg (show 0 ≤ r-(D-1) by grind)
      (show 0 ≤ r+(D-1) by grind)
    grind

#print axioms stability
#print axioms exponentObstruction
#print axioms threePointSharpness
#print axioms balancedIdentity
#print axioms envelopeAndRigidity
#print axioms foldedComparison
#print axioms reflectedKernel
#print axioms covarianceIntegrand
#print axioms blochReduction
#print axioms derivativeNumerator
#print axioms slopeDecreasing
#print axioms branchFactor
#print axioms lowWidthBracket
#print axioms highWidthDecreasing
#print axioms threshold
#print axioms branchChoice
#print axioms noInteriorMinimum
end PC90058
