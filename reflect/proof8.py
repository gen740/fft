"""Generate Lean witnesses for the real, paired and complex base circuits."""
from reflect import plan
from .audit import RealGraph, Pair, schedule, direct
from .emit import issue


def gates(stream, size, cost, domain):
    coeff = [('1', 'one')]
    outputs = []
    n = 0

    def wire(j):
        m = max(abs(j) - size, 0)
        v = f'h{abs(j)}'
        for k in range(m + 1, n + 1):
            v = f'(g{k}.inc {v})'
        return v

    for line in stream.splitlines()[1:]:
        tag, *args = line.split()
        if tag == 'P':
            continue  # reference mapping, no arithmetic
        if tag == 'C':
            exponent, = args
            coeff.append({'2': ('2', 'two'), '-1': ('h', 'hc'),
                          '1': ('(2*h)', '(mul two hc)')}[exponent])
        elif tag == 'F':
            a, b, c = map(int, args)
            assert 1 <= abs(a) <= size+n and 1 <= abs(b) <= size+n and 0 <= c < len(coeff)
            val, ok = coeff[c]
            if b < 0:
                val, ok = '-'+val, f'(neg {ok})'
            j = size + n + 1
            acc = ('-' if a < 0 else '') + f'v{abs(a)} a'
            print(f'  let v{j} : W {domain} R := fun a => {acc} + {val}*v{abs(b)} a')
            print(f'  obtain ⟨A{n+1},g{n+1},h{j}⟩ := emit {wire(a)} {wire(b)} '
                  f'{str(a > 0).lower()} {ok} v{j} (by')
            print(f'    intro a; dsimp only [v{j},Rotation.sign]; grind)')
            n += 1
            prefix = 'g1' if n == 1 else f'prefix{n-1}.seq g{n}'
            print(f'  have prefix{n} := {prefix}')
        else:
            assert tag == 'Y'
            a, b = map(int, args)
            assert 1 <= a <= size+n and 0 <= b <= size+n
            outputs.append((wire(a), wire(b) if b else None))
    assert n == cost
    print(f'  refine ⟨A{n}, prefix{n}, ?_⟩')
    return outputs, ','.join(f'v{i}' for i in range(1, n+size+1))


def theorem(size, mode, cost):
    name = mode + str(size)
    root = 'i' if size == 4 else '(h+i*h)'
    assumptions = '(i : R) (hi : i*i = -1)'
    if size == 8:
        assumptions += ' (h : R) (hh : 2*h*h = 1) (hc : ok h)'
    print('\nset_option linter.unusedSimpArgs false in')
    print('set_option maxHeartbeats 8000000 in')
    print(f'theorem {name} {assumptions}')
    if mode == 'complex':
        print('''    : ∃ B, Run (initial R 8) (complexCost 3) B ∧
      ∀ k, k < 8 → Have B i (FT 8 (signal i) (h+i*h) k) := by
  let A0 := initial R 8''')
        for j in range(16):
            print(f'  let v{j+1} : W (Samples R) R := fun a => (a {j//2}).{1+j%2}')
            side = 'inr' if j%2 else 'inl'
            print(f'  have h{j+1} : A0 v{j+1} := ⟨{j//2},by decide,.{side} rfl⟩')
        rows, wires = gates(plan(8, policy='direct').slp, 16, cost, '(Samples R)')
        count = 8
    else:
        pair = mode == 'pair'
        inputs = size * (1 + pair)
        count = size//2 + 1
        exp = size.bit_length()-1
        print(f'    {{I : Type}} (A0 : Ctx I R) (x : Nat → W I R) (live : ∀ j, j < {inputs} → A0 (x j)) :')
        print(f'    ∃ B, Run A0 (layer {exp-2}).{mode}.cost B ∧ ∀ k, k < {count} →')
        if pair:
            print(f'      let p := FT {size} x {root} k')
            print(f'      let q := FT {size} (fun j => x (j+{size})) {root} k')
            print(f'      BinPort B i {size//2} k (fun a => p a + q a) ∧')
            print(f'      BinPort B i {size//2} k (fun a => p a - q a) := by')
        else:
            print(f'      BinPort B i {size//2} k (FT {size} x {root} k) := by')
        for j in range(inputs):
            print(f'  let v{j+1} := x {j}')
            print(f'  have h{j+1} : A0 v{j+1} := live {j} (by decide)')
        g = Pair(exp+1) if pair else RealGraph(exp)
        schedule(g, 'short')
        stream = issue(g, direct(g))[0].split('ABFMA 3 ')[1]
        rows, wires = gates(stream, inputs, cost, 'I')
    assert len(rows) == count * (2 if mode == 'pair' else 1)
    print('  intro k hk')
    simp = 'FT,bin,evalAt,signal,Nat.reduceAdd,Semiring.pow_succ,Semiring.pow_zero,'
    if size == 8:
        powers = ['1', 'h+i*h', 'i', '-h+i*h', '-1', '-h-i*h', '-i', 'h-i*h']
        print('  have p0 : (h+i*h)^0 = 1 := Semiring.pow_zero _')
        for j in range(1, count):
            print(f'  have p{j} : (h+i*h)^{j} = {powers[j]} := by rw [Semiring.pow_succ,p{j-1}]; grind')
        simp += ','.join(f'p{j}' for j in range(count)) + ','
    print('  have splitK : ' + ' ∨ '.join(f'k = {j}' for j in range(count)) + ' := by omega')
    print('  rcases splitK with ' + ' | '.join(['rfl']*count))
    for j in range(count):
        if mode == 'pair':
            print('  · constructor')
        for a, b in rows[j::count]:
            pad = '    ' if mode == 'pair' else '  '
            if b:
                print(f'{pad}· refine ⟨_,_,{a},{b},?_⟩')
                print(f'{pad}  intro a')
            else:
                print(f'{pad}· refine Eq.mpr (congrArg _ ?_) {a}')
                print(f'{pad}  funext a')
            print(f'{pad}  simp only [{simp}{wires}]')
            print(f'{pad}  grind (ringSteps := 500000) only')
    print(f'\n#print axioms {name}')


if __name__ == '__main__':
    print("""import Pruned

-- Generated by python3 -B -m reflect.proof8.
namespace ReflectFFT
open Lean.Grind FmaFFT FmaFFT.Circuit FmaFFT.Circuit.Scalars
variable {R : Type} [CommRing R] [Scalars R]

-- DC and Nyquist have no sine wire.
def BinPort {I : Type} (B : Ctx I R) (i : R) (half k : Nat) (v : W I R) :=
  if k = 0 ∨ k = half then B v else Have B i v""")
    for args in [(4, 'real', 6), (4, 'pair', 17), (8, 'real', 19),
                 (8, 'pair', 46), (8, 'complex', 47)]:
        theorem(*args)
    print('end ReflectFFT')
