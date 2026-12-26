"""Static counts from Clang 21 AT&T output with the same build flags as the exact timing."""
import re, sys, csv
from collections import Counter
from pathlib import Path
# Follow calls from each transform entry. Reject loops and unexpected
# branches. Count memory operands separately from instruction categories.
# A memory-source FMA contributes to both arith and load. Spill and Reload
# are byte counts in compiler annotations, not hardware counter values.
fns={}
active=None
if not __debug__ or len(sys.argv)!=2:
    raise SystemExit("usage: python3 -B assembly.py kernels.s")
for raw in Path(sys.argv[1]).read_text().splitlines():
 if raw.startswith('_ZN') and 'abfft' in raw and 'Exact' in raw and ':' in raw:
    active=raw.split(':')[0]
    fns[active]=[]
 if raw.startswith('.Lfunc_end'):active=None
 if active:fns[active].append(raw)
out=csv.writer(sys.stdout,lineterminator='\n')
fields='instructions arith moves shuffle load store Spill Reload'.split()
out.writerow(['routine','blocks',*fields])
for job in ['Exact10249transform','ExactAVX10244core','ExactAVX102411interleaved']:
 fn,=[f for f in fns if job in f]
 todo=[fn]
 stats=Counter()
 seen=set()
 while todo:
    code=todo.pop()
    assert code not in seen
    seen.add(code)
    for l in fns[code]:
        if not l.startswith('\t'):continue
        line=l.partition('#')[0].strip()
        if not line or line[0]=='.':continue
        parts=line.split(None,1)
        inst=parts[0]
        if inst in ['jmp','callq']:
            dst=parts[1].strip()
            assert dst in fns,dst
            todo.append(dst)
        else: assert not inst.startswith('j'),line
        stats['instructions']+=1
        if not inst.startswith('v'):continue
        stats['vec']+=1
        if inst.startswith(('vfm','vfnm','vmul','vadd','vsub','vhadd','vhsub')):
            stats['arith']+=1
            if inst.endswith('sd'):stats['scalar']+=1
            elif '%ymm' in line:stats['four']+=1
            else:stats['two']+=1
        if inst.startswith(('vmov','vbroadcast')):stats['moves']+=1
        if inst.startswith(('vperm','vshuf','vunp','vextract','vinsert','vblend')):stats['shuffle']+=1
        if '(' in line:
            stats['store' if line.endswith(')') else 'load']+=1
        sp=re.search(r'(\d+)-byte (?:Folded )?(Spill|Reload)',l)
        if sp:stats[sp[2]]+=int(sp[1])
 out.writerow([job,len(seen)-1,*[stats[k] for k in fields]])
