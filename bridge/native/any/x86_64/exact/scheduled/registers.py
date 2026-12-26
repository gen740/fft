"""Trace architectural SIMD register names in Clang AT&T AVX2 kernels.

Usage: python3 -B registers.py kernels.s > registers.csv

XMMn and YMMn share one name. Full-name liveness includes explicit sources
and the implicit FMA destination read. Liveness tracks whole names without lane masks
or hardware renaming. live_steps sums the counts just before SIMD instructions,
excluding terminal vzeroupper. full_steps counts boundaries with all 16 names live.
No SIMD values pass between these void functions. Every
block must define its own operands. A same-source XOR defines a fresh zero.

copies are full XMM/XMM or YMM/YMM moves between different registers.
copy_to_fma counts FMAs whose tied destination was last defined by such a
copy. It need not be the immediate next instruction. The 132 and 213 forms
overwrite a factor, 231 overwrites the addend. mem* counts the subset with
a memory operand, including constants and spill reloads. Those operands
are factors for 132 and 231 and addends for 213.
"""
from collections import Counter
import csv
from pathlib import Path
import re
import sys

FIELDS = ('simd copies copy_to_fma fma132 fma213 fma231 mem132 mem213 mem231 '
          'peak_live live_steps full_steps add_lanes mul_lanes fma_lanes').split()
REG = re.compile(r'%[xy]mm([0-9]|1[0-5])\b')
FMA = re.compile(r'vfn?m(?:add|sub)(132|213|231)[ps]d')
COPY = re.compile(r'vmov(?:[au]p[ds]|dq[au])')
# For these VEX instructions all sources precede the explicit destination.
NORMAL = re.compile(
    r'v(?:mov(?:[au]p[ds]|dq[au]|[hl]p[ds]|hlps|lhps|ddup|sd|q)|broadcast(?:sd|f128)|'
    r'(?:h?add|h?sub|mul)[ps]d|(?:blend|shuf|unpck[lh])p[ds]|'
    r'perm(?:p[ds]|ilp[ds]|q|2[fi]128)|(?:insert|extract)[fi]128|p?xor(?:p[ds])?)')
SCALAR = {'addq','andq','leaq','movq','popq','pushq','retq','subq'}


def effects(line, counts, copied):
    op, args = line.split(None, 1)
    dest = args.rsplit(',', 1)[-1].strip()
    regs = [int(x) for x in REG.findall(args)]
    assert regs and not re.search(r'%[xyz]mm', REG.sub('', args)), line
    fma = FMA.fullmatch(op)
    # Count every active-width lane, including any redundant or unused ones
    # that a compiler introduces. A scalar VEX operation counts only once.
    if fma or op.startswith(('vadd','vsub','vmul','vhadd','vhsub')):
        assert op.endswith(('sd','pd')), line
        width = 1 if op.endswith('sd') else (4 if '%ymm' in args else 2)
        category = 'fma' if fma else 'mul' if op.startswith('vmul') else 'add'
        counts[category+'_lanes'] += width
    if REG.fullmatch(dest):
        write = regs.pop()
    else:
        assert dest.endswith(')') and op.startswith(('vmov','vextract')), line
        write = None
    reads = set(regs)
    if fma:
        form = fma[1]
        assert write is not None and len(regs) == 2 - int('(' in args), line
        reads.add(write)
        counts['fma'+form] += 1
        counts['mem'+form] += '(' in args
        counts['copy_to_fma'] += write in copied
    else:
        assert NORMAL.fullmatch(op), line
        if op.startswith(('vxor','vpxor')) and len(regs) == 2 and len(reads) == 1:
            reads.clear()
    copied.discard(write)
    if COPY.fullmatch(op) and '(' not in args and reads != {write}:
        assert len(regs) == 1 and write is not None
        counts['copies'] += 1
        copied.add(write)
    return write, reads


def trace(lines):
    counts, copied, steps = Counter(), set(), []
    cleared = False
    for line in lines:
        op = line.split()[0]
        if op in SCALAR:
            assert 'mm' not in line, line
        elif op == 'vzeroupper':
            cleared = True
        else:
            assert not cleared, line
            steps.append(effects(line, counts, copied))
    counts['simd'] = len(steps)
    live = set()
    for write, reads in reversed(steps):
        live.discard(write)
        live.update(reads)
        counts['peak_live'] = max(counts['peak_live'], len(live))
        counts['live_steps'] += len(live)
        counts['full_steps'] += len(live) == 16
    assert not live, ('unexpected live-in', live)
    return counts


def functions(lines, cls):
    pattern = re.compile(r'^(_ZN5abfft' + str(len(cls)) + cls +
                         r'\d+(core|interleaved|[bp]\d+)E\w*):')
    blocks, names = {}, {}
    code = None
    for raw in lines:
        if m := pattern.match(raw):
            sym, name = m.groups()
            assert name not in blocks and code is None
            names[sym] = name
            blocks[name] = code = []
        elif raw.startswith('.Lfunc_end'):
            code = None
        elif code is not None:
            line = raw.partition('#')[0].strip()
            if line and not line.startswith('.'):
                code.append(line)
    assert code is None
    return blocks, names


def report(lines, cls, writer):
    blocks, names = functions(lines, cls)
    for layout, entry in [('split','core'), ('interleaved','interleaved')]:
        total, seen = Counter(), set()
        for line in blocks[entry]:
            op, *args = line.split()
            if op in SCALAR or op == 'vzeroupper':
                assert 'mm' not in line
                continue
            assert op in ('callq','jmp'), line
            block = names[args[0]]
            assert block not in seen
            seen.add(block)
            c = trace(blocks[block])
            writer.writerow([cls, layout, block, *(c[k] for k in FIELDS)])
            peak = max(total['peak_live'], c['peak_live'])
            total.update(c)
            total['peak_live'] = peak
        assert seen
        if '--strict' in sys.argv[2:]:
            assert (total['add_lanes'],total['mul_lanes'],total['fma_lanes'])==(4262,0,17978), (cls,layout,total)
        writer.writerow([cls, layout, 'total', *(total[k] for k in FIELDS)])


if __name__ == '__main__':
    if not __debug__ or sys.argv[2:] not in ([],['--strict']) or len(sys.argv)<2:
        raise SystemExit('usage: python3 -B registers.py kernels.s [--strict]')
    lines = Path(sys.argv[1]).read_text().splitlines()
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['routine','layout','block', *FIELDS])
    for cls in ('ExactAVX1024','Scheduled1024'):
        report(lines, cls, writer)
