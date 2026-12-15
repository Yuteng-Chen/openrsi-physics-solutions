/-
  Finite moment obstruction in Section 4. Lean 4.35.0, standard library only.
  The inputs are the degree constraints on exterior profiles and the full
  three-wise moment equations stated in the manuscript. The proof here does
  not assume a bound on the number of profiles or a catalogue of graphs.
-/
import Std

set_option maxHeartbeats 4000000
set_option maxRecDepth 8000
namespace AME84

def c2 (x : Nat) := x * (x-1) / 2
def c3 (x : Nat) := x * (x-1) * (x-2) / 6

-- u counts half the degree-one vertices, w counts the degree-two vertices.
structure Profile where
  n : Nat
  h : Nat
  u : Nat
  w : Nat

def admissible (r : Nat) (s : Profile) : Prop :=
  s.n ≤ r ∧ s.h + r ≤ 7 ∧ 2*s.u+s.w ≤ s.n ∧
  2*s.n ≤ 6+s.u+s.w ∧
  (2*s.u+s.w < s.n → 2 ≤ s.h ∧ s.h ≤ 3) ∧
  (s.u > 0 → 2 ≤ s.n ∧ 1 ≤ s.h ∧ s.h ≤ 2) ∧
  (s.w > 0 → 3 ≤ s.n ∧ s.h ≤ 1)

instance (r : Nat) (p : Profile) : Decidable (admissible r p) := by
  unfold admissible
  infer_instance

abbrev Vector15 := Nat → Int

def features (n h e w : Nat) : Vector15
  | 0 => 1
  | 1 => h
  | 2 => c2 h
  | 3 => c3 h
  | 4 => n
  | 5 => (n*h : Nat)
  | 6 => (n*c2 h : Nat)
  | 7 => c2 n
  | 8 => (h*c2 n : Nat)
  | 9 => c3 n
  | 10 => e
  | 11 => (e*n : Nat)
  | 12 => (e*h : Nat)
  | 13 => w
  | 14 => if n=0 then 1 else 0
  | _ => 0

def evaluate (r : Nat) (v : Vector15) : Int :=
  if r=3 then
    v 1 - v 2 + v 3 - v 4 + v 7 + 2*v 10 - v 11 + v 13
  else if r=4 then
    12*v 1 - 12*v 2 + 5*v 3 - 5*v 4 - 4*v 5 + 4*v 6 + 6*v 7 - 3*v 9
  else
    -10*v 0 + 6*v 2 + 6*v 4 - 2*v 6 - 3*v 7 + v 9 + v 10 - v 13 + 10*v 14

def ext (s : Profile) : Vector15 := features s.n s.h (s.u+s.w) s.w
def interior (r : Nat) : Vector15 := features r (7-r) (c2 r) (r*c2 (r-1))

theorem nonneg3 : ∀ (n : Fin 4) (h : Fin 5) (u : Fin 2) (w : Fin 4),
    admissible 3 ⟨n,h,u,w⟩ → 0 ≤ evaluate 3 (ext ⟨n,h,u,w⟩) := by decide +kernel

theorem nonneg4 : ∀ (n : Fin 5) (h : Fin 4) (u : Fin 3) (w : Fin 5),
    admissible 4 ⟨n,h,u,w⟩ → 0 ≤ evaluate 4 (ext ⟨n,h,u,w⟩) := by decide +kernel

theorem nonneg5 : ∀ (n : Fin 6) (h : Fin 3) (u : Fin 3) (w : Fin 6),
    admissible 5 ⟨n,h,u,w⟩ → 0 ≤ evaluate 5 (ext ⟨n,h,u,w⟩) := by decide +kernel

theorem nonnegative (r : Nat) (hr : 3 ≤ r ∧ r ≤ 5) (s : Profile)
    (hs : admissible r s) : 0 ≤ evaluate r (ext s) := by
  rcases s with ⟨n,h,u,w⟩
  have b := hs
  simp only [admissible] at b
  have cases : r = 3 ∨ r = 4 ∨ r = 5 := by omega
  rcases cases with rfl | rfl | rfl
  · exact nonneg3 ⟨n,by omega⟩ ⟨h,by omega⟩ ⟨u,by omega⟩ ⟨w,by omega⟩ hs
  · exact nonneg4 ⟨n,by omega⟩ ⟨h,by omega⟩ ⟨u,by omega⟩ ⟨w,by omega⟩ hs
  · exact nonneg5 ⟨n,by omega⟩ ⟨h,by omega⟩ ⟨u,by omega⟩ ⟨w,by omega⟩ hs

-- Three-coordinate moments in the conditional slice of full mass 128.
-- Component 14 is only a one-sided bound, used solely for r = 5.
def moments (r : Nat) : Vector15 :=
  let q := 7-r
  fun i => ((match i with
  | 0 => 128
  | 1 => 64*q
  | 2 => 32*c2 q
  | 3 => 16*c3 q
  | 4 => 96*r
  | 5 => 48*r*q
  | 6 => 24*r*c2 q
  | 7 => 72*c2 r
  | 8 => 36*q*c2 r
  | 9 => 54*c3 r
  | 10 => 48*c2 r
  | 11 => 12*c2 r*(8+3*(r-2))
  | 12 => 24*q*c2 r
  | 13 => 24*r*c2 (r-1)
  | 14 => 1
  | _ => 0 : Nat) : Int)

def full (r : Nat) : List Profile → Vector15
  | [] => fun i => 12 * interior r i
  | s::tail => fun i => ext s i + full r tail i

theorem linear (r : Nat) (x y : Vector15) :
    evaluate r (fun i => x i + y i) = evaluate r x + evaluate r y := by
  simp only [evaluate]
  split
  · omega
  · split <;> omega

theorem contribution (r : Nat) (hr : 3 ≤ r ∧ r ≤ 5)
    (l : List Profile) (hl : ∀ s ∈ l, admissible r s) :
    evaluate r (full r []) ≤ evaluate r (full r l) := by
  induction l with
  | nil => exact Int.le_refl _
  | cons s l ih =>
    have hn := nonnegative r hr s (hl s (by simp))
    have htail := ih (by
      intro t ht
      exact hl t (List.mem_cons_of_mem _ ht))
    rw [show full r (s :: l) = (fun i => ext s i + full r l i) from rfl, linear]
    omega

theorem upper (r : Nat) (hr : 3 ≤ r ∧ r ≤ 5) (v : Vector15)
    (h : ∀ i < 14, v i = moments r i) (last : r = 5 → v 14 ≤ 1) :
    evaluate r v ≤ evaluate r (moments r) := by
  have h14 : r=5 → v 14 ≤ moments r 14 := by
    intro r5
    exact last r5
  unfold evaluate
  split
  · simp only [h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide),
      h 7 (by decide), h 10 (by decide), h 11 (by decide), h 13 (by decide)]
    omega
  · split
    · simp only [h 1 (by decide), h 2 (by decide), h 3 (by decide), h 4 (by decide),
        h 5 (by decide), h 6 (by decide), h 7 (by decide), h 9 (by decide)]
      omega
    · have hend := h14 (by omega)
      simp only [h 0 (by decide), h 2 (by decide), h 4 (by decide), h 6 (by decide),
        h 7 (by decide), h 9 (by decide), h 10 (by decide), h 13 (by decide)]
      omega

theorem separation (r : Nat) (hr : 3 ≤ r ∧ r ≤ 5) :
    evaluate r (moments r) < evaluate r (full r []) := by
  have cases : r=3 ∨ r=4 ∨ r=5 := by omega
  rcases cases with rfl | rfl | rfl <;> decide +kernel

/-- No list of exterior profiles, of any length, satisfies these moments. -/
theorem no_mass_twelve_profile (r : Nat) (hr : 3 ≤ r ∧ r ≤ 5)
    (l : List Profile) (hl : ∀ s ∈ l, admissible r s)
    (hm : ∀ i < 14, full r l i = moments r i)
    (h0 : r=5 → full r l 14 ≤ 1) : False := by
  have smaller := separation r hr
  have lower := contribution r hr l hl
  have cap := upper r hr (full r l) hm h0
  omega

#print axioms no_mass_twelve_profile

-- Section 5. S ≤ 60 follows directly from at most six hits and mass at most ten.
theorem moment_equality (m S : Nat) (hm : m ≤ 10) (hs : 30 ≤ S) (hs' : S ≤ 60)
    (hc : S*S ≤ m*(S+60)) : m=10 ∧ S=30 := by
  have f : ∀ (x : Fin 11) (y : Fin 61),
      30 ≤ y.val → y.val*y.val ≤ x.val*(y.val+60) → x.val=10 ∧ y.val=30 := by
    decide +kernel
  exact f ⟨m,by omega⟩ ⟨S,by omega⟩ hs hc

theorem impossible_incidences (m S v hits : Nat)
    (hm : m ≤ 10) (hs : 30 ≤ S) (hs' : S ≤ 60)
    (hc : S*S ≤ m*(S+60)) (cost : m+4 ≤ v)
    (selected : hits = 6*6) (equality : m=10 → S=30 → hits=3*v) : False := by
  have h := moment_equality m S hm hs hs' hc
  have h' := equality h.1 h.2
  omega

#print axioms impossible_incidences
end AME84
