import Std

/-!
Scalar identities for the opposite-side construction in bridge/SHORT-PROOF.md.
All variables live in an exact commutative ring. A product of a coefficient and
a wire denotes the value carried by that wire at the point of use. These are
local identities, independent of the FFT index decomposition and gate counts.
-/
namespace FmaFFT

variable {R : Type} [Lean.Grind.CommRing R]

/-- Keep D at j and G at j' = j + r/2. The two B outputs share S.
The factors of two are folded into the coefficients of the two wires.
The last two equations recover C with ε = -1 and +1 respectively. -/
theorem oppositeSides (uD uG scaleD scaleG wireD wireG : R) :
    let vD := scaleD * wireD
    let vG := scaleG * wireG
    let keptD := uD + vD
    let keptG := uG - vG
    let s := keptD + keptG
    let b := s + (2 * scaleG) * wireG
    let b' := s - (2 * scaleD) * wireD
    b = keptD + (uG + vG) ∧
    b' = (uD - vD) + keptG ∧
    -(b - 2 * keptD) = keptD - (uG + vG) ∧
    b' - 2 * keptG = (uD - vD) - keptG := by
  grind

/-- At k = 0, keeping D makes C = 2D - B in each coordinate.
For P = B and Q = iC the Q coordinates are (-Cᵢ, Cᵣ). -/
theorem zeroAnglePair (dr di gr gi : R) :
    let br := dr + gr
    let bi := di + gi
    let cr := 2 * dr - br
    let ci := 2 * di - bi
    br = 1 * br - 0 * (di - gi) ∧
    bi = 1 * bi + 0 * (dr - gr) ∧
    -ci = -(0 * br) - 1 * (di - gi) ∧
    cr = -(0 * bi) + 1 * (dr - gr) := by
  grind

/-- Absorb a previous scale into the final coefficient. With δ = ±1,
the other output can be restored from either the wire or the even input. -/
theorem scaledPair (even δ coeff scale wire : R) :
    let keep := even + (δ * coeff * scale) * wire
    let other := even - (δ * coeff * scale) * wire
    keep = even + δ * (coeff * (scale * wire)) ∧
    other = even - δ * (coeff * (scale * wire)) ∧
    keep - (2 * δ * coeff * scale) * wire = other ∧
    2 * even - keep = other := by
  grind

/-- The refined step allows either recovery sign σ, shared by the two
children. The residuals rD and rG need only be available as scaled wires. -/
theorem signedOppositeSides (σ keptD keptG rD rG : R) (hs : σ * σ = 1) :
    let otherD := σ * keptD + rD
    let otherG := σ * keptG + rG
    let s := keptD + σ * keptG
    let b := s + rG
    let b' := σ * s + rD
    b = keptD + otherG ∧ b' = otherD + keptG ∧
    -(b - 2 * keptD) = keptD - otherG ∧
    b' - 2 * keptG = otherD - keptG := by
  grind

/-- At the equal angle the real coordinate uses E₁ = U - V and p.
The two final equations restore the opposite sides with signs (+1, -1). -/
theorem equalAngleReal (u v δ h p a : R) :
    let e₁ := u - v
    let w := e₁ + (δ * h) * p
    let yp := w + 2 * v
    let yq := w - (2 * δ * h) * a
    yp = (u + v) + δ * (h * p) ∧
    yq = (u - v) + δ * (h * (p - 2 * a)) ∧
    yp - (2 * δ * h) * p = (u + v) - δ * (h * p) ∧
    2 * e₁ - yq = (u - v) - δ * (h * (p - 2 * a)) := by
  grind

/-- The imaginary coordinate uses E₀ = U + V and q instead.
The opposite sides now have recovery signs (-1, +1). -/
theorem equalAngleImag (u v δ h q b : R) :
    let e₀ := u + v
    let w := e₀ + (δ * h) * q
    let yp := w + (2 * δ * h) * b
    let yq := w - 2 * v
    yp = (u + v) + δ * (h * (q + 2 * b)) ∧
    yq = (u - v) + δ * (h * q) ∧
    2 * e₀ - yp = (u + v) - δ * (h * (q + 2 * b)) ∧
    yq - (2 * δ * h) * q = (u - v) - δ * (h * q) := by
  grind

#print axioms oppositeSides
#print axioms zeroAnglePair
#print axioms scaledPair
#print axioms signedOppositeSides
#print axioms equalAngleReal
#print axioms equalAngleImag
end FmaFFT
