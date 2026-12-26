"""Audit two straight-line schedules in Clang x86-64 Linux output.

Run with the AT&T assembly of bench.cpp, optionally supplying the ELF object
assembled from that file for function sizes. Each total includes the entry
function plus every block it calls. Sizes omit inter-function padding.

Source liveness counts named C++ values after each statement, from definition
to (but excluding) final use. A vector contributes one value regardless of
width. Live steps sum these counts. Excess steps sum max(0, live - 16) for
all named scalar and vector values. Constants, anonymous subexpressions,
scratch locations and compiler reordering are outside this model. The x/s
read counts refer to explicit loads of 1, 2 or 4 doubles in the source.

Assembly categories match ../assembly.py. Vector memory operands count
even when folded into arithmetic. half_moves is a subset of moves (vmovh*
or vmovl*). Spill/reload bytes use Clang's annotations. None of these are
hardware counter readings.
"""
import argparse
from collections import Counter
import csv
from pathlib import Path
import re
import struct
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify import Trace

FIELDS = (
    'instructions arith moves half_moves shuffle load store spill_bytes reload_bytes '
    'peak_live peak_vectors live_steps vector_steps excess_steps '
    'x1 x2 x4 s1 s2 s4'
).split()


def sizes(path):
    """Function st_size entries from an unstripped little-endian x86-64 .o."""
    data = path.read_bytes()
    assert data[:6] == b'\x7fELF\x02\x01' and data[16:20] == b'\x01\x00>\x00'
    offset, = struct.unpack_from('<Q', data, 40)
    stride, count = struct.unpack_from('<HH', data, 58)
    sections = [struct.unpack_from('<IIQQQQI', data, offset + i*stride)
                for i in range(count)]
    symtab, = [s for s in sections if s[1] == 2]  # SHT_SYMTAB
    names = sections[symtab[6]][4]
    result = {}
    for i in range(symtab[4], symtab[4]+symtab[5], 24):
        name, info, _, index, _, size = struct.unpack_from('<IBBHQQ', data, i)
        if index and info & 15 == 2:  # STT_FUNC
            start = names + name
            result[data[start:data.index(b'\0', start)].decode()] = size
    return result


class Values(Trace):
    def load(self, buf, i, n):
        self.stats[buf+str(n)] += 1
        return super().load(buf, i, n)

    def block(self, lines):
        self.local = {}
        self.stats = stats = Counter()
        for line in lines:
            self.statement(line)
        live = set()
        for line in reversed(lines):
            if m := re.match(r'constauto(\w+)=', line):
                live.discard(m[1])
            for word in re.findall(r'\b\w+\b', line.partition('=')[-1]):
                if word in self.local:
                    live.add(word)
            vectors = sum(len(self.local[v]) > 1 for v in live)
            stats['peak_live'] = max(stats['peak_live'], len(live))
            stats['peak_vectors'] = max(stats['peak_vectors'], vectors)
            stats['live_steps'] += len(live)
            stats['vector_steps'] += vectors
            stats['excess_steps'] += max(0, len(live)-16)
        assert not live
        return stats


def source(header, entry):
    raw = header.read_text()
    text = ''.join(raw.split())
    # Collect bodies by line so vector literals cannot terminate a block.
    blocks = {}
    for name, body in re.findall(r'void ([bp]\d+)\([^)]*\) *\{(.*?)\n\}', raw, re.S):
        blocks[name] = [''.join(l.split()) for l in body.splitlines() if l.strip()]
    pattern = r'void' + entry + r'\([^)]*\)\{alignas\(64\)doubles\[(\d+)\];(.*?)\}'
    size, calls = re.findall(pattern, text)[0]
    trace = Values(int(size), entry == 'interleaved')
    report = {fn: trace.block(blocks[fn]) for fn in re.findall(r'([bp]\d+)\(x,y,s\);', calls)}
    assert not trace.remaining and trace.mem['y'] == trace.outputs
    return report


def parse(lines, class_name, lengths):
    # Itanium ABI spelling for both struct members and inline block functions.
    start = re.compile(r'^(_ZN5abfft' + str(len(class_name)) + class_name +
                       r'\d+(core|interleaved|[pb]\d+)E\w*):')
    functions, names = {}, {}
    active = None
    for raw in lines:
        if raw.startswith('.Lfunc_end'):
            active = None
        if m := start.match(raw):
            symbol, name = m.groups()
            assert name not in functions
            names[symbol] = name
            active = Counter()
            calls = []
            functions[name] = (active, calls)
            if lengths:
                active['text_bytes'] = lengths[symbol]
        if active is None or not raw.startswith('\t'):
            continue
        line = raw.partition('#')[0].strip()
        if not line or line[0] == '.':
            continue
        op, *args = line.split(None, 1)
        active['instructions'] += 1
        if op in ('callq','jmp'):
            calls.append(args[0])
        else:
            assert not op.startswith(('j','call','loop')), line
        if not op.startswith('v'):
            continue
        active['arith'] += op.startswith(('vfm','vfnm','vmul','vadd','vsub','vhadd','vhsub'))
        active['moves'] += op.startswith(('vmov','vbroadcast'))
        active['half_moves'] += op.startswith(('vmovh','vmovl'))
        active['shuffle'] += op.startswith(('vperm','vshuf','vunp','vextract','vinsert','vblend'))
        if '(' in line:
            active['store' if line.endswith(')') else 'load'] += 1
        if m := re.search(r'(\d+)-byte (?:Folded )?(Spill|Reload)', raw):
            active[m[2].lower() + '_bytes'] += int(m[1])
    return functions, names


def report(writer, fields, lines, lengths, class_name, path):
    functions, names = parse(lines, class_name, lengths)
    for entry, layout in [('core','split'), ('interleaved','interleaved')]:
        src = source(path, entry)
        wrapper, calls = functions[entry]
        assert [names[s] for s in calls] == list(src), 'unexpected call order or block folding'
        total = wrapper.copy()
        for block, values in src.items():
            asm, callees = functions[block]
            assert not callees
            values.update(asm)
            writer.writerow([class_name, layout, block, *(values[k] for k in fields)])
            for k in fields:
                if k.startswith('peak_'):
                    total[k] = max(total[k], values[k])
                else:
                    total[k] += values[k]
        writer.writerow([class_name, layout, 'total', *(total[k] for k in fields)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('assembly', type=Path)
    parser.add_argument('--object', type=Path, help='matching unstripped ELF64 object')
    args = parser.parse_args()
    if not __debug__:
        parser.error('enable assertions')
    lines = args.assembly.read_text().splitlines()
    lengths = sizes(args.object) if args.object else None
    fields = FIELDS + (['text_bytes'] if lengths else [])
    writer = csv.writer(sys.stdout, lineterminator='\n')
    writer.writerow(['routine','layout','block', *fields])
    report(writer, fields, lines, lengths, 'ExactAVX1024', HERE.parent/'exact_avx.hpp')
    report(writer, fields, lines, lengths, 'Scheduled1024', HERE/'scheduled.hpp')


if __name__ == '__main__':
    main()
