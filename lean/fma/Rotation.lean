import Std

/-!
The five-gate rotation in bridge/SHORT-PROOF.md. The program is indexed by
the number of available wires. Its coefficients and routing depend only on
the angle and the retained side. No data wire may be used as a coefficient.
-/
namespace FmaFFT.Rotation

variable {R : Type} [Lean.Grind.CommRing R]

/-- A positive sign is encoded by true. -/
def sign (pos : Bool) : R := if pos then 1 else -1

/-- One signed FMA appends a wire at index zero and shifts all old indices. -/
inductive Program (R : Type) : Nat → Type
  | input : Program R 4
  | fma {n : Nat} (prev : Program R n) (coeff : R) (src : Fin n)
      (positive : Bool) (acc : Fin n) : Program R (n+1)

def Program.eval {n : Nat} (input : Fin 4 → R) : Program R n → Fin n → R
  | .input => input
  | .fma prev coeff src positive acc =>
    let w := prev.eval input
    Fin.cases (coeff * w src + sign positive * w acc) w

/-- t is the reduced coefficient, s its inverse. -/
def five (ε η : Bool) (t s : R) : Program R 9 :=
  let e : R := sign ε
  let f : R := sign η
  let z := Program.input.fma (-e*t) 1 η 0
  let p := z.fma (2*e*t) 4 true 0
  let q := p.fma (-2*f*e) 4 ε 1
  let u := q.fma (-f*(1+t*t)) 3 true 1
  u.fma (t+s) 5 true 1

def Program.gates {n : Nat} : Program R n → Nat
  | .input => 0
  | .fma p _ _ _ _ => p.gates + 1

theorem fiveCost (ε η : Bool) (t s : R) : (five ε η t s).gates = 5 := rfl

def inputs (a b x y : R) : Fin 4 → R := fun i =>
  match i.val with
  | 0 => a
  | 1 => b
  | 2 => x
  | _ => y

theorem wires (ε η : Bool) (t s a b x y : R) :
    let z := sign η * a - sign ε * t * b
    let p := z + 2 * sign ε * t * y
    let q := sign ε * z - 2 * sign η * sign ε * x
    let u := p - sign η * (1+t*t) * a
    let v := q + (t+s) * b
    let w := (five ε η t s).eval (inputs a b x y)
    w 4 = z ∧ w 3 = p ∧ w 2 = q ∧ w 1 = u ∧ w 0 = v := by
  change let z := -sign ε * t * b + sign η * a
         let p := 2*sign ε*t*y + (1:R)*z
         let q := -2*sign η*sign ε*x + sign ε*z
         let u := -sign η*(1+t*t)*a + (1:R)*p
         let v := (t+s)*b + (1:R)*q
         z = _ ∧ p = _ ∧ q = _ ∧ u = _ ∧ v = _
  grind

/-- Each of Re P, Im P, Re Q, Im Q is a wire paired with a precomputed
    coefficient. The final butterfly uses that coefficient in its FMA. -/
def route (η : Bool) (h t s : R) : (R × Fin 9) × (R × Fin 9) × (R × Fin 9) × (R × Fin 9) :=
  if η then ((h,3), (h*t,0), (h*s,1), (h,2))
  else ((h*s,1), (-h,2), (h,3), (-h*t,0))

def read (w : Fin 9 → R) (sel : R × Fin 9) : R := sel.1 * w sel.2

/-- With B=(a,b), K=(x,y), C=ε(B-2K), the five FMAs yield the four
    coordinates of P=αB+iβC and Q=−βB+iαC as scaled wires. -/
theorem rotation (ε η : Bool) (h t s a b x y : R) (inv : s*t = 1) :
    let c := sign ε * (a-2*x)
    let d := sign ε * (b-2*y)
    let α := if η then h else h*t
    let β := if η then h*t else h
    let w := (five ε η t s).eval (inputs a b x y)
    let (pr,pi,qr,qi) := route η h t s
    read w pr = α*a - β*d ∧ read w pi = α*b + β*c ∧
    read w qr = -β*a - α*d ∧ read w qi = α*c - β*b := by
  obtain ⟨_,hp,hq,hu,hv⟩ := wires ε η t s a b x y
  cases η <;> simp only [route, read, Bool.false_eq_true, ↓reduceIte, hp, hq, hu, hv]
  all_goals cases ε <;> simp only [sign, Bool.false_eq_true, ↓reduceIte] <;> grind

#print axioms rotation

/-- Recombine the four scaled wires into the two contributions in fourBins.
    The retained input K is D for ε=false, G for ε=true. -/
theorem complexRotation (ε η : Bool) (h t s i dr di gr gi : R)
    (inv : s*t = 1) (hi : i^2 = -1) :
    let D := dr + i*di
    let G := gr + i*gi
    let α := if η then h else h*t
    let β := if η then h*t else h
    let x := if ε then gr else dr
    let y := if ε then gi else di
    let w := (five ε η t s).eval (inputs (dr+gr) (di+gi) x y)
    let (pr,pi,qr,qi) := route η h t s
    read w pr + i * read w pi = α*(D+G) + i*β*(D-G) ∧
    read w qr + i * read w qi = -β*(D+G) + i*α*(D-G) := by
  have val := rotation ε η h t s (dr+gr) (di+gi)
    (if ε then gr else dr) (if ε then gi else di) inv
  dsimp only at val ⊢
  obtain ⟨pr,pi,qr,qi⟩ := val
  rw [pr, pi, qr, qi]
  cases ε <;> simp only [sign, Bool.false_eq_true, ↓reduceIte] <;> grind

#print axioms complexRotation
end FmaFFT.Rotation
