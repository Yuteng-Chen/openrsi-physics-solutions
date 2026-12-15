import Std

open Lean Grind
namespace ThreePoint
variable {R : Type} [CommRing R]
section
variable [LE R] [LT R]
  [Std.IsLinearOrder R] [Std.LawfulOrderLT R] [OrderedRing R]

/-- A dual certificate for the spectral pencil. a,b,c are the powered
distances, multiplied by the value at zero. T is the desired threshold. -/
theorem bound {x y z X Y Z a b c T : R}
    (hx : 0 ≤ x) (hy : 0 ≤ y) (hz : 0 ≤ z)
    (hX : 0 ≤ X) (hY : 0 ≤ Y) (hZ : 0 ≤ Z)
    (hxy : a ≤ x+y) (hxz : b ≤ x+z) (hyz : c ≤ y+z)
    (one : T ≤ Y*a+Z*b)
    (two : T ≤ X*a+Z*c)
    (three : T ≤ X*b+Y*c)
    (four : 2*T ≤ (X+Y-Z)*a + (X+Z-Y)*b + (Y+Z-X)*c) :
    T ≤ X*x+Y*y+Z*z := by
  by_cases h : Y+Z ≤ X
  · have ha := OrderedRing.mul_le_mul_of_nonneg_left hxy hY
    have hb := OrderedRing.mul_le_mul_of_nonneg_left hxz hZ
    have hs := OrderedRing.mul_le_mul_of_nonneg_right h hx
    grind
  by_cases i : X+Z ≤ Y
  · have ha := OrderedRing.mul_le_mul_of_nonneg_left hxy hX
    have hc := OrderedRing.mul_le_mul_of_nonneg_left hyz hZ
    have hs := OrderedRing.mul_le_mul_of_nonneg_right i hy
    grind
  by_cases j : X+Y ≤ Z
  · have hb := OrderedRing.mul_le_mul_of_nonneg_left hxz hX
    have hc := OrderedRing.mul_le_mul_of_nonneg_left hyz hY
    have hs := OrderedRing.mul_le_mul_of_nonneg_right j hz
    grind
  have ha := OrderedRing.mul_le_mul_of_nonneg_left hxy (show 0 ≤ X+Y-Z by grind)
  have hb := OrderedRing.mul_le_mul_of_nonneg_left hxz (show 0 ≤ X+Z-Y by grind)
  have hc := OrderedRing.mul_le_mul_of_nonneg_left hyz (show 0 ≤ Y+Z-X by grind)
  grind

end

/-- At q = 1 the first and last pair meet because c = a+b and
the spectral trace relation gives Z=X+Y. -/
theorem endpoint {X Y Z a b c : R} (h : Z=X+Y) (ht : c=a+b) :
    Y*a+Z*b = X*b+Y*c ∧
    (X+Y-Z)*a + (X+Z-Y)*b + (Y+Z-X)*c=2*(Y*a+Z*b) := by
  constructor <;> grind
#print axioms bound
#print axioms endpoint
end ThreePoint
