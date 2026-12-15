/- PC-90066. Two-pivot estimate for q = 1-d, 0 < d <= 1/13.
   This file covers the algebra once the analytic power bounds are supplied. -/
import Std
set_option maxHeartbeats 2500000
open Lean.Grind Std
namespace LargeP
variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

theorem chordEnds : 21*39^13 < (100:Nat)*35^13 ∧
    271*52^13 < (1080:Nat)*47^13 := by decide +kernel

-- A=sum a_i, D=sum a_i^q, U=P^q, t=weight on the 2P pivot.
structure Inputs (P A d t D U : R) : Prop where
  lo : 14 ≤ P
  hi : P ≤ 15
  mass : A = 86+P
  small : 0 ≤ d
  limit : 13*d ≤ 1
  mix : 3*t*A = 3*P-2*d*A
  concave : 3*D ≤ A*(3-4*d)
  exponential : P*(1-3*d) ≤ U

variable {P A d t D U : R}
theorem weights (h : Inputs P A d t D U) :
    2 ≤ 25*t ∧ 20*t ≤ 3 := by
  rcases h with ⟨pl,ph,ha,ds,dl,mix,_,_⟩
  have a : 100 ≤ A := by grind
  have b : A ≤ 101 := by grind
  have da := OrderedRing.mul_le_mul_of_nonneg_right dl (show 0 ≤ A by grind)
  have pa := OrderedRing.mul_nonneg ds (show 0 ≤ A by grind)
  constructor
  · by_cases ok : 2 ≤ 25*t
    · exact ok
    have := OrderedRing.mul_pos (show 0 < 2-25*t by grind) (show 0 < A by grind)
    grind
  · by_cases ok : 20*t ≤ 3
    · exact ok
    have := OrderedRing.mul_pos (show 0 < 20*t-3 by grind) (show 0 < A by grind)
    grind

theorem costs (h : Inputs P A d t D U) :
    34*d ≤ 86-(1-t)*D ∧ 34*d ≤ U-t*D := by
  obtain ⟨tl,th⟩ := weights h
  rcases h with ⟨pl,ph,ha,ds,dl,mix,hD,hU⟩
  have neg := OrderedRing.mul_le_mul_of_nonneg_left hD (show 0 ≤ 1-t by grind)
  have pos := OrderedRing.mul_le_mul_of_nonneg_left hD (show 0 ≤ t by grind)
  have mixd := congrArg (fun z => z*d) mix
  have had := congrArg (fun z => z*d) ha
  have ad := OrderedRing.mul_nonneg (show 0 ≤ A by grind) ds
  have atMost := OrderedRing.mul_le_mul_of_nonneg_left
     (show A*(3-4*d) ≤ 101*3 by grind) ds
  have lower := OrderedRing.mul_le_mul_of_nonneg_right
     (show 100 ≤ A by grind) (show 0 ≤ 3-4*d by grind)
  have pd := OrderedRing.mul_le_mul_of_nonneg_right ph ds
  have atLeast := OrderedRing.mul_le_mul_of_nonneg_left
    (show 100*35 ≤ 13*(A*(3-4*d)) by grind) ds
  constructor <;> grind

-- B=21+A, C=21+A/P. The identity below avoids division.
theorem constantPart (h : Inputs P A d t D U)
    {C : R} (hc : P*C=21*P+A) (hc' : C ≤ 29) :
    (108-135*d)*28 ≤
    28*(1-t)*(21+A)*(1-2*d)+14*t*C*(2-d)+26*34*d := by
  obtain ⟨tl,th⟩ := weights h
  rcases h with ⟨pl,ph,ha,ds,dl,mix,_,_⟩
  have link : 3*t*C = 63*t+3-2*d* (C-21) := by
    have z : A*(3*t*C-(63*t+3-2*d*(C-21)))=0 := by grind
    by_cases b : 3*t*C < 63*t+3-2*d*(C-21)
    · have := OrderedRing.mul_pos (show 0 < A by grind)
        (show 0 < (63*t+3-2*d*(C-21))-3*t*C by grind)
      grind
    by_cases b' : 63*t+3-2*d*(C-21) < 3*t*C
    · have := OrderedRing.mul_pos (show 0 < A by grind)
        (show 0 < 3*t*C-(63*t+3-2*d*(C-21)) by grind)
      grind
    grind
  have ab := OrderedRing.mul_le_mul_of_nonneg_right
    (show 92 ≤ 21+A-C by grind) ds
  have term1 := OrderedRing.mul_le_mul_of_nonneg_left
    (show (21+A) ≤ 122 by grind) (show 0 ≤ 1-t by grind)
  have b1 := OrderedRing.mul_le_mul_of_nonneg_left
    (show 25*((1-t)*(21+A)) ≤ 23*122 by grind) ds
  have term2 := OrderedRing.mul_le_mul_of_nonneg_left hc' (show 0 ≤ t by grind)
  have b2 := OrderedRing.mul_le_mul_of_nonneg_left
    (show 20*(t*C) ≤ 3*29 by grind) ds
  grind

-- X=tau_q(M(0)), Y=tau_q(M(2)), V=tau_q(M(2P))/P^q.
-- S is the sum over the 21 negative eigenvalues alone.
theorem twoPivot (h : Inputs P A d t D U)
    {C X Y V S : R} (hc : P*C=21*P+A) (hc' : C ≤ 29)
    (hx : 0 ≤ X) (hy : 0 ≤ Y) (hv : 0 ≤ V)
    (bridge : 13*X ≤ 14*(Y+V))
    (pivot1 : (21+A)*(1-2*d)*X-D*Y ≤ S)
    (pivot2 : C*(2-d)*X-2*D*V ≤ 2*S) :
    (108-135*d)*X ≤ 86*Y+U*V+S := by
  obtain ⟨tl,th⟩ := weights h
  obtain ⟨cy,cv⟩ := costs h
  have one := OrderedRing.mul_le_mul_of_nonneg_left pivot1 (show 0 ≤ 1-t by grind)
  have two := OrderedRing.mul_le_mul_of_nonneg_left pivot2 (show 0 ≤ t by grind)
  have a := OrderedRing.mul_le_mul_of_nonneg_right cy hy
  have b := OrderedRing.mul_le_mul_of_nonneg_right cv hv
  have c := OrderedRing.mul_le_mul_of_nonneg_left bridge h.small
  have u := OrderedRing.mul_le_mul_of_nonneg_right (constantPart h hc hc') hx
  grind
#print axioms chordEnds
#print axioms weights
#print axioms costs
#print axioms constantPart
#print axioms twoPivot
end LargeP

namespace LargeP
variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]
/-- End of the proof in log coordinates. Here r = log Rq, n = log 108,
b = log ||B||p, s = log ||S||p, z = log 27.1. The norm product estimate
becomes hypothesis product. This step works for noninteger p. -/
theorem finalExponent {p q k r n b s z : R}
    (rel : q*(p+1) = p) (hp : 1 ≤ p) (hk : 0 < k)
    (product : k*r + p*b ≤ q*(k*n + p*b + s))
    (margin : (1-q)*(z-n) < r-n) :
    k*(n+(p+1)*(r-n)) ≤ p*(s-b) ∧ k*z < p*(s-b) := by
  have h := OrderedRing.mul_le_mul_of_nonneg_left product (show 0 ≤ p+1 by grind)
  have b1 : (p+1)*(q*(k*n+p*b+s)) = p*(k*n+p*b+s) := by
    rw [← Semiring.mul_assoc,show (p+1)*q=p by grind]
  have h1 : k*(n+(p+1)*(r-n)) ≤ p*(s-b) := by grind
  have hm := OrderedRing.mul_pos (show 0 < p+1 by grind)
      (show 0 < r-n-(1-q)*(z-n) by grind)
  have b2 : (p+1)*((1-q)*(z-n))=z-n := by
    rw [← Semiring.mul_assoc,show (p+1)*(1-q)=1 by grind]
    grind
  have hh : 0 < n+(p+1)*(r-n)-z := by grind
  have fin := OrderedRing.mul_pos hk hh
  grind
#print axioms finalExponent
end LargeP
