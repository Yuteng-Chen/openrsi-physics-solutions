import Std
open Lean.Grind Std
namespace Radius
set_option maxHeartbeats 2000000
variable {R : Type} [CommRing R] [LE R] [LT R]
  [IsLinearOrder R] [LawfulOrderLT R] [OrderedRing R]

-- r is the distance to the center F+4Z, w the tail norm.
theorem tail (r w d : R) (hw : 0 ≤ w) (hwd : w ≤ d) (hd : 2*d ≤ 3)
    (sphere : 4 ≤ r+w)
    (dist : 1000*r*r ≤ 16000 + 1000*d*d - 2592*d) :
    136*d ≤ 1000*w := by
  have h1 := OrderedRing.mul_nonneg (show 0 ≤ r+w-4 by grind)
    (show 0 ≤ r+4-w by grind)
  have h2 := OrderedRing.mul_nonneg hw hw
  have h3 := OrderedRing.mul_nonneg (show 0 ≤ d by grind) (show 0 ≤ 3-2*d by grind)
  grind

-- z is sqrt(0.136 d). The loss estimate is 0.205 z^2 + 0.269 d.
theorem gain (z d : R) (hd : 0 < d) (h : 2*d ≤ 3) (hz : 0 ≤ z)
    (he : 1000*z*z = 136*d) :
    205*z*z+269*d < 1000*z := by
  have k := OrderedRing.mul_nonneg (show 0 ≤ d by grind) (show 0 ≤ 3-2*d by grind)
  by_cases fail : 205*z*z+269*d < 1000*z
  · exact fail
  have t := OrderedRing.mul_nonneg (show 0 ≤ 297*d-1000*z by grind)
    (show 0 ≤ 297*d+1000*z by grind)
  grind
#print axioms tail
#print axioms gain
end Radius
