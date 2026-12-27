import Recursive

namespace ReflectFFT
open Lean.Grind FmaFFT
variable {R : Type} [CommRing R] (t : RootTable R)

-- Expanded semantics before scalar sharing. The paired branch distributes
-- the Walsh transform over the even and rotated odd terms separately.
abbrev Sig (R : Type) := Nat → R
structure Stage (R : Type) where
  lane : Sig R → Sig R
  pair : Sig R → Sig R → Nat → R × R
  root : Sig R → Sig R → Sig R

def base (d : Nat) : Stage R :=
  let f := recursiveFFT t d
  ⟨f, fun x y k => (f x k + f y k, f x k - f y k),
   fun x y k => f x k + t.i*f y k⟩

def parts (d : Nat) (e o : Stage R) (x : Sig R) (k : Nat) :=
  let r := 2^(d+1)
  let j := FmaFFT.offset r k
  let a := e.lane (fun l => x (2*l))
  let z := o.pair (fun l => x (4*l+1)) (minusOne x r) j
  let p := t.α d j*z.1 + t.i*t.β d j*z.2
  let q := -t.β d j*z.1 + t.i*t.α d j*z.2
  if k < r then (a j,p) else if k < 2*r then (a (j+r),q)
  else if k < 3*r then (a j,-p) else (a (j+r),-q)

def combineStage (d : Nat) (e o : Stage R) : Stage R :=
  let f := parts t d e o
  ⟨fun x k => (f x k).1 + (f x k).2,
   fun x y k =>
     let a := f x k
     let b := f y k
     ((a.1+b.1)+(a.2+b.2), (a.1-b.1)+(a.2-b.2)),
   fun x y k =>
     let a := f x k
     let b := f y k
     (a.1+t.i*b.1)+(a.2+t.i*b.2)⟩

def stages : Nat → Stage R
  | 0 => base t 0
  | 1 => base t 1
  | d+2 => combineStage t d (stages (d+1)) (stages d)

private theorem sumParts (d : Nat) (x : Sig R) (k : Nat) :
    let a := parts t d (base t (d+1)) (base t d) x k
    a.1+a.2 = recursiveFFT t (d+2) x k := by
  rw [recursiveFFT]
  simp only [parts,base, Ring.sub_eq_add_neg]
  split <;> first | rfl | (split <;> first | rfl | (split <;> rfl))

theorem stagesEq (d : Nat) : stages t d = base t d := by
  suffices stages t d = base t d ∧ stages t (d+1) = base t (d+1) from this.1
  induction d with
  | zero => exact ⟨rfl,rfl⟩
  | succ d ih =>
    refine ⟨ih.2,?_⟩
    rw [stages,ih.1,ih.2]
    unfold combineStage
    conv => rhs; unfold base
    dsimp only
    congr 1
    · funext x k; exact sumParts t d x k
    · funext x y k
      rw [← sumParts t d x k, ← sumParts t d y k]
      apply Prod.ext <;> simp only <;> grind
    · funext x y k
      rw [← sumParts t d x k, ← sumParts t d y k]
      grind

private theorem linear (x y : Sig R) (z : R) (n : Nat) :
    evalAt (fun l => x l + t.i*y l) z n = evalAt x z n + t.i*evalAt y z n := by
  induction n with
  | zero => simp only [evalAt]; grind
  | succ n ih => simp only [evalAt,ih]; grind

theorem allBins (d : Nat) (x y : Sig R) (k : Nat) (hk : k < 2^(d+1)) :
    (stages t d).root x y k =
      bin (2^(d+1)) (fun l => x l + t.i*y l) (t.ρ d) k := by
  rw [stagesEq]
  simp only [base, recursiveCorrect t d _ k hk, bin]
  exact (linear t x y _ _).symm

#print axioms allBins

structure Mirror (t : RootTable R) where
  star : R → R
  zero : star 0 = 0
  one : star 1 = 1
  add : ∀ a b, star (a+b) = star a + star b
  mul : ∀ a b, star (a*b) = star a * star b
  inv : ∀ d, star (t.ρ d) * t.ρ d = 1

variable (c : Mirror t)
private theorem starPow (z : R) (k : Nat) : c.star (z^k) = (c.star z)^k := by
  induction k with
  | zero => simp only [Semiring.pow_zero,c.one]
  | succ k ih => rw [Semiring.pow_succ,c.mul,ih,Semiring.pow_succ]



private theorem powerProduct (a : R) (m n : Nat) : a^(m*n) = (a^m)^n := by
  induction n with
  | zero => rw [Nat.mul_zero, Semiring.pow_zero, Semiring.pow_zero]
  | succ n ih => rw [Nat.mul_succ, Semiring.pow_add, ih, Semiring.pow_succ]

private theorem period (d : Nat) : (t.ρ d)^(2^(d+1)) = 1 := by
  induction d with
  | zero => rw [t.two]; grind
  | succ d ih =>
    rw [Nat.pow_succ, Nat.mul_comm, powerProduct, t.square, ih]

private theorem reflected (d k : Nat) (hk : k ≤ 2^(d+1)) :
    c.star ((t.ρ d)^k) = (t.ρ d)^(2^(d+1)-k) := by
  have h : c.star ((t.ρ d)^k) * (t.ρ d)^k = 1 := by
    induction k with
    | zero => simp only [Semiring.pow_zero,c.one,Semiring.mul_one]
    | succ k ih =>
      have p := ih (by omega)
      rw [Semiring.pow_succ,c.mul]
      have q := c.inv d
      grind
  have g : (t.ρ d)^k * (t.ρ d)^(2^(d+1)-k) = 1 := by
    rw [← Semiring.pow_add,Nat.add_sub_of_le hk,period]
  exact calc
    _ = c.star ((t.ρ d)^k) * ((t.ρ d)^k * (t.ρ d)^(2^(d+1)-k)) := by rw [g,Semiring.mul_one]
    _ = _ := by rw [← Semiring.mul_assoc,h,Semiring.one_mul]

def Fixed (x : Sig R) := ∀ j, c.star (x j) = x j

private theorem starEval (x : Sig R) (hx : Fixed t c x) (z : R) (n : Nat) :
    c.star (evalAt x z n) = evalAt x (c.star z) n := by
  induction n with
  | zero => exact c.zero
  | succ n ih => rw [evalAt,c.add,ih,c.mul,hx n,starPow,evalAt.eq_2]

-- No access to a hidden upper half, even for the last output.
def readHalf (d : Nat) (f : Fin (2^d+1) → R) (k : Fin (2^(d+1))) : R :=
  if h : k.val ≤ 2^d then f ⟨k.val,by omega⟩
  else c.star (f ⟨2^(d+1)-k.val,by have := Nat.pow_succ 2 d; omega⟩)

theorem restore (d : Nat) (x : Sig R) (hx : Fixed t c x)
    (k : Fin (2^(d+1))) :
    readHalf t c d (fun j => (stages t d).lane x j.val) k =
      bin (2^(d+1)) x (t.ρ d) k.val := by
  rw [stagesEq]
  simp only [readHalf,base]
  split
  · exact recursiveCorrect t d x _ k.isLt
  · rw [recursiveCorrect t d x _ (by have := k.isLt; omega)]
    unfold bin
    rw [starEval t c x hx,reflected t c d _ (by omega),Nat.sub_sub_self (Nat.le_of_lt k.isLt)]

theorem mirroredRoot (d : Nat) (x y : Sig R) (hx : Fixed t c x) (hy : Fixed t c y)
    (k : Fin (2^(d+1))) :
    readHalf t c d (fun j => (stages t d).lane x j.val) k +
      t.i * readHalf t c d (fun j => (stages t d).lane y j.val) k =
      bin (2^(d+1)) (fun l => x l + t.i*y l) (t.ρ d) k.val := by
  rw [restore t c d x hx,restore t c d y hy]
  exact (linear t x y _ _).symm

#print axioms mirroredRoot

def expandHalf (d : Nat) (f : Sig R) (k : Nat) : R :=
  if h : k < 2^(d+1) then readHalf t c d (fun j => f j.val) ⟨k,h⟩ else 0

def packed (d : Nat) (a : Stage R) : Stage R :=
  ⟨fun x => expandHalf t c d (a.lane x),
   fun x y k => (expandHalf t c d (fun j => (a.pair x y j).1) k,
                 expandHalf t c d (fun j => (a.pair x y j).2) k),
   a.root⟩

def compactStage : Nat → Stage R
  | 0 => packed t c 0 (base t 0)
  | 1 => packed t c 1 (base t 1)
  | d+2 => packed t c (d+2) (combineStage t d (compactStage (d+1)) (compactStage d))

def Agrees (d : Nat) (a b : Stage R) :=
  ∀ k, k < 2^(d+1) → ∀ x, Fixed t c x →
    a.lane x k = b.lane x k ∧ ∀ y, Fixed t c y →
      a.pair x y k = b.pair x y k ∧ a.root x y k = b.root x y k

private theorem packedOK (d : Nat) (a : Stage R) (ha : Agrees t c d a (base t d)) :
    Agrees t c d (packed t c d a) (base t d) := by
  intro k hk x hx
  have sub (u v : R) : c.star (u-v) = c.star u - c.star v := by
    have h := c.add (u-v) v
    rw [show u-v+v = u by grind] at h
    grind
  have full (z : Sig R) (hz : Fixed t c z) :
      expandHalf t c d (recursiveFFT t d z) k = recursiveFFT t d z k := by
    have h := restore t c d z hz ⟨k,hk⟩
    rw [stagesEq] at h
    rw [expandHalf,dite_eq_left hk]
    exact h.trans (recursiveCorrect t d z k hk).symm
  have small (j : Nat) (hj : j ≤ 2^d) := ha j (by have := Nat.pow_succ 2 d; omega) x hx
  have fx := full x hx
  constructor
  · simp only [packed,expandHalf,dite_eq_left hk,readHalf,base] at fx ⊢
    split
    · exact (ha k hk x hx).1
    · rename_i h
      rw [(small _ (by have := Nat.pow_succ 2 d; omega)).1]
      rw [dite_eq_right h] at fx; exact fx
  intro y hy
  refine ⟨?_,(ha k hk x hx).2 y hy |>.2⟩
  have fy := full y hy
  simp only [packed,expandHalf,dite_eq_left hk,readHalf,base] at fx fy ⊢
  split
  · exact ((ha k hk x hx).2 y hy).1
  · rename_i h
    have p := ((small (2^(d+1)-k) (by have := Nat.pow_succ 2 d; omega)).2 y hy).1
    simp only [dite_eq_right h] at fx fy
    rw [p]
    simp only [base,c.add,sub,fx,fy]

private theorem mergeOK (d : Nat) (e o : Stage R)
    (he : Agrees t c (d+1) e (base t (d+1))) (ho : Agrees t c d o (base t d)) :
    Agrees t c (d+2) (combineStage t d e o) (base t (d+2)) := by
  intro k hk x hx
  have same (z : Sig R) (hz : Fixed t c z) :
      parts t d e o z k = parts t d (base t (d+1)) (base t d) z k := by
    let r := 2^(d+1)
    let j := FmaFFT.offset r k
    have h : j < r := by
      have hn : 2^(d+2+1) = r*2*2 := by unfold r; rw [Nat.pow_succ,Nat.pow_succ]
      unfold j FmaFFT.offset
      grind
    have hn : 2^(d+1+1) = r*2 := Nat.pow_succ _ _
    have ev (l : Nat) (hl : l < r*2) := (he l (by omega) (fun i => z (2*i)) (fun _ => hz _)).1
    have odd := ((ho j h (fun i => z (4*i+1)) (fun _ => hz _)).2 (minusOne z r) (fun _ => hz _)).1
    simp only [parts]
    rw [odd,ev j (by omega),ev (j+r) (by omega)]
  have eq : base t (d+2) = combineStage t d (base t (d+1)) (base t d) := by
    rw [← stagesEq t (d+2),stages,stagesEq t d,stagesEq t (d+1)]
  rw [eq]
  constructor
  · simp only [combineStage,same x hx]
  intro y hy
  simp only [combineStage,same x hx,same y hy,and_self]

theorem compactCorrect (d : Nat) : Agrees t c d (compactStage t c d) (base t d) := by
  suffices ∀ n, Agrees t c n (compactStage t c n) (base t n) from this d
  intro n
  induction n using Nat.strongRecOn with
  | ind n ih =>
    match n with
    | 0 | 1 => rw [compactStage]; apply packedOK; simp [Agrees]
    | j+2 => rw [compactStage]; exact packedOK t c _ _ (mergeOK t c j _ _ (ih _ (by omega)) (ih _ (by omega)))

#print axioms compactCorrect

theorem compactDFT (d : Nat) (x y : Sig R) (hx : Fixed t c x) (hy : Fixed t c y)
    (k : Nat) (hk : k < 2^(d+1)) :
    (compactStage t c d).root x y k =
      bin (2^(d+1)) (fun l => x l + t.i*y l) (t.ρ d) k := by
  rw [((compactCorrect t c d k hk x hx).2 y hy).2, ← stagesEq]
  exact allBins t d x y k hk

#print axioms compactDFT
end ReflectFFT
