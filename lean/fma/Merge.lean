import Split
import Rotation

namespace FmaFFT
open Lean.Grind Rotation
variable {R : Type} [CommRing R]

/-- Given the two Walsh sums and the retained child, the concrete five-FMA
    program and the final butterflies return four actual Fourier bins. -/
theorem mergeBins (a : Nat → R) (r k : Nat) (hr : 0 < r)
    (w i : R) (hi : i^2 = -1) (hw : w^r = i)
    (ε η : Bool) (h t s : R) (inv : s*t = 1)
    (hz : w^k = (if η then h else h*t) + i*(if η then h*t else h))
    (unit : (if η then h else h*t)^2 + (if η then h*t else h)^2 = 1)
    (dr di gr gi br bi x y : R)
    (hd : bin r (fun j => a (4*j+1)) (w^4) k = dr+i*di)
    (hg : bin r (minusOne a r) (w^4) k = gr+i*gi)
    (hbr : br = dr+gr) (hbi : bi = di+gi)
    (hx : x = if ε then gr else dr) (hy : y = if ε then gi else di) :
    let E := bin (2*r) (fun j => a (2*j)) (w^2)
    let X := bin (4*r) a w
    let wires := (five ε η t s).eval (inputs br bi x y)
    let (pr,pi,qr,qi) := route η h t s
    let P := read wires pr + i * read wires pi
    let Q := read wires qr + i * read wires qi
    X k = E k + P ∧ X (k+r) = E (k+r) + Q ∧
    X (k+2*r) = E k - P ∧ X (k+3*r) = E (k+r) - Q := by
  have split := fourBins a r k hr w i _ _ hi hw hz unit
  have rot := complexRotation ε η h t s i dr di gr gi inv hi
  dsimp only at split rot ⊢
  rw [hd, hg] at split
  rw [hbr, hbi, hx, hy, rot.1, rot.2]
  exact split

/-- At k=0 the retained side is D. Recover D−G coordinatewise from 2D−B.
    Multiplication by i here just swaps and signs the two real coordinates. -/
theorem mergeZero (a : Nat → R) (r : Nat) (hr : 0 < r)
    (w i : R) (hi : i^2 = -1) (hw : w^r = i)
    (B D : R) (hd : D = bin r (fun j => a (4*j+1)) (w^4) 0)
    (hb : B = D + bin r (minusOne a r) (w^4) 0) :
    let E := bin (2*r) (fun j => a (2*j)) (w^2)
    let X := bin (4*r) a w
    let Q := i*(2*D-B)
    X 0 = E 0 + B ∧ X r = E r + Q ∧
    X (2*r) = E 0 - B ∧ X (3*r) = E r - Q := by
  have split := fourBins a r 0 hr w i 1 0 hi hw
    (by rw [Semiring.pow_zero]; grind) (by grind)
  dsimp only at split ⊢
  simp only [Nat.zero_add] at split
  rw [split.1, split.2.1, split.2.2.1, split.2.2.2, hb, hd]
  grind

#print axioms mergeBins
#print axioms mergeZero
end FmaFFT
