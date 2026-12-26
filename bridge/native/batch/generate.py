"""Generate paired split-complex NEON code from the frozen FFT circuit."""
from collections import defaultdict
from pathlib import Path
import argparse
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from partition import partition
from diamond_cpu import sign_program

N = 1024
BASE = N * 2


def groups(stages, parts, width, leaf):
    result = defaultdict(list)
    for (stage, k), gates in parts.items():
        if stages[stage] == 32 and leaf == 16:
            # The 32-point codelets begin with a 125-gate even subtransform.
            result[stage, -1] = gates[:125]
            result[stage, 0] = gates[125:]
        else:
            result[stage, k // width].extend(gates)
    return result


def allocate(blocks, op, out, recycle, layout):
    """Allocate a contiguous run per codelet. Some values live across two levels."""
    owner = {w: i for i, gates in enumerate(blocks) for w in gates}
    assert len(owner) == sum(map(len, blocks)) == len(op) == 22240
    assert owner.keys() == op.keys()
    inputs = [dict() for _ in blocks]
    last = {}
    seen = set(range(1, BASE + 1))
    for i, gates in enumerate(blocks):
        for w in gates:
            for v in map(abs, op[w][:2]):
                assert v in seen
                if owner.get(v) != i:
                    inputs[i][v] = None
                    last[v] = i
            seen.add(w)
    order = {}
    for incoming in inputs:
        for v in incoming:
            order.setdefault(v, len(order))
    position = {v: (v-1)//2 + (v % 2 == 0)*N for v in range(1, BASE+1)}
    position.update(out)
    active = []
    cursor = 0
    outputs = []
    for i, gates in enumerate(blocks):
        assert all(v in position for v in inputs[i])
        run = [w for w in gates if w in last]
        if layout == 'first':
            run.sort(key=order.__getitem__)
        if layout == 'last':
            run.sort(key=lambda w: (last[w],order[w]))
        if layout == 'future':
            run.sort(key=last.__getitem__)
        assert out.keys().isdisjoint(run)
        outputs.append([w for w in gates if w in last or w in out])
        if not run:
            continue
        low = cursor
        if recycle:
            # Keep the previous interval through its last read. Inputs and outputs
            # of each individual call are disjoint even when they share work[].
            active = [x for x in active if x[2] >= i]
            low = 0
            for a, b, life in sorted(active):
                if low + len(run) <= a:
                    break
                low = b
            active.append((low, low + len(run), max(last[w] for w in run)))
        for w in run:
            position[w] = low
            low += 1
        cursor = max(cursor, low)
    return inputs, outputs, position, cursor


def generate(width=1, leaf=16, recycle=True, gather=True, packed=True, layout="original"):
    stages, op, out, parts, _ = partition(10)
    cuts = groups(stages, parts, width, leaf)
    blocks = list(cuts.values())
    origin = {w: (stage, k == -1) for (stage, k), gates in cuts.items() for w in gates}
    inputs, outputs, position, cursor = allocate(blocks, op, out, recycle, layout)
    sign, _ = sign_program(10, out, list(op.values()), None)
    assert all(sign[w] == 1 for w in out)
    constants, code, calls = {}, {}, []
    for incoming, gates, outgoing in zip(inputs, blocks, outputs):
        lines, coeff, name = [], {}, {}
        args, formal = [], []

        def pointer(role, base, ids, read):
            if not ids:
                return 0
            offset = min(position[x] for x in ids)
            formal.append(('const ' if read else '') + 'double *__restrict ' + role)
            args.append(f'{base}+{offset*2}')
            return offset

        off_x = pointer('X', 'src', [v for v in incoming if v <= BASE], True)
        chunkids = defaultdict(list)
        source = {}
        for v in incoming:
            if v > BASE:
                chunkids[origin[v] if gather else 0].append(v)
        # Normalize each producer independently so repeated merger bodies intern.
        for i, ids in enumerate(chunkids.values()):
            role = 'A' + str(i)
            off = pointer(role, 'work', ids, True)
            for v in ids:
                source[v] = role, off
        off_b = pointer('B', 'work', [w for w in outgoing if w not in out], False)
        off_y = pointer('Y', 'dst', [w for w in outgoing if w in out], False)

        def put(w, expr):
            assert w not in name
            name[w] = f'x{len(name)}'
            lines.append(f'const V {name[w]}={expr};')

        for v in incoming:
            var, off = ('X', off_x) if v <= BASE else source[v]
            put(v, f'vld1q_f64({var}+{(position[v]-off)*2})')
        for w in gates:
            a, b, c = op[w]
            su = sign[abs(a)] * sign[w] * (1 if a > 0 else -1)
            sv = sign[abs(b)] * sign[w] * (1 if b > 0 else -1)
            x = ('-' if su < 0 else '') + name[abs(a)]
            y = name[abs(b)]
            if c == 1:
                expr = x + ('-' if sv < 0 else '+') + y
            else:
                func = 'vfmaq' if sv > 0 else 'vfmsq'
                if packed and c != 2:
                    k = coeff.setdefault(c, len(coeff))
                    expr = f'{func}_laneq_f64({x},{y},c{k//2},{k%2})'
                else:
                    expr = f'{func}_n_f64({x},{y},{c.hex()})'
            put(w, expr)
            if w in outgoing:
                var, off = ('Y', off_y) if w in out else ('B', off_b)
                lines.append(f'vst1q_f64({var}+{(position[w]-off)*2},{name[w]});')
        if coeff:
            rows = tuple(coeff)
            if len(rows) % 2:
                rows += (0.,)
            idx = constants.setdefault(rows, len(constants))
            args.append(f'k{idx}')
            formal.append('const double *__restrict C')
            loads = [f'const V c{k}=vld1q_f64(C+{2*k});' for k in range(len(rows)//2)]
            lines = loads + lines
        body = '(' + ','.join(formal) + '){\n' + '\n'.join(lines) + '\n}'
        idx = code.setdefault(body, len(code))
        calls.append(f'f{idx}({",".join(args)});')
    yield '// Generated by batch/generate.py from results/1024.slp.gz'
    yield '#pragma once\n#include <arm_neon.h>\nnamespace abfft { struct Pair1024 {\nusing V=float64x2_t;'
    for rows, k in constants.items():
        vals = ','.join(x.hex() for x in rows)
        yield f'alignas(16) static constexpr double k{k}[]={{ {vals} }};'
    for body, k in code.items():
        yield f'__attribute__((noinline)) static void f{k}' + body
    yield '// Two separate buffers of 4096 doubles. At sample k, lane j has real'
    yield '// offset 2*k+j and imaginary offset 2048+2*k+j. Positive, unscaled.'
    yield '__attribute__((noinline)) static void transform(const double *__restrict src, double *__restrict dst){'
    yield f'alignas(128) double work[{cursor*2}];'
    yield from calls
    yield '}\n}; }'


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Enable assertions')
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--width', type=int, choices=[1, 2, 4, 8], default=1)
    parser.add_argument('--leaf', type=int, choices=[16, 32], default=16)
    parser.add_argument('--no-recycle', action='store_true')
    parser.add_argument('--no-gather', action='store_true')
    parser.add_argument('--no-packed', action='store_true')
    parser.add_argument('--layout', choices=['original', 'first', 'last', 'future'], default='original')
    a = parser.parse_args()
    print('\n'.join(generate(a.width, a.leaf, not a.no_recycle, not a.no_gather, not a.no_packed, a.layout)))
