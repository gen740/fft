"""Trace each lane of the generated C++ kernel against the frozen scalar program.

The parser only accepts the local generator's expression subset. An integer
models a signed wire, a float models a binary64 constant. All gate matches
are exact. This tests wiring and lowering, not machine-code semantics or
the prior mathematical proof of the scalar program.
"""
from collections import Counter
import gzip
import hashlib
import math
from pathlib import Path
import re
import sys

HERE = Path(__file__).resolve().parent
HASH = '1b848651de0afd493675f28606554c7293fd763b40cd5e97ff1ccaa58a06b6a2'
if not __debug__:
    raise SystemExit('enable assertions')


def canonical(a, b, c):
    """Match ±(a + c*b), allowing operand exchange only for unit additions."""
    assert type(a) is type(b) is int and type(c) is float and c != 0
    if c < 0:
        b,c = -b,-c
    if c == 1 and abs(b) < abs(a):
        a,b = b,a
    sign = 1 if a > 0 else -1
    return (a*sign,b*sign,c),sign


def oracle():
    raw = gzip.decompress((HERE/'gates.txt.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest() == HASH
    rows = raw.decode('ascii').splitlines()
    outputs = list(map(int, rows.pop().split()))
    gates = {}
    for w,line in enumerate(rows,2049):
        x,y,c = line.split()
        key,s = canonical(int(x),int(y),float.fromhex(c))
        assert key not in gates and max(map(abs,key[:2])) < w
        gates[key] = s*w
    assert len(gates) == 22240 and len(outputs) == 2048
    assert sum(k[2]==1 for k in gates) == 4262
    return gates,outputs


class Trace:
    def __init__(self, size, packed):
        self.remaining,self.outputs = oracle()
        self.widths = Counter()
        x = [2*j+t for t in (1,2) for j in range(1024)]
        if packed:
            x = list(range(1,2049))
            self.outputs = [self.outputs[j+t] for j in range(1024) for t in (0,1024)]
        self.mem = dict(x=x,y=[None]*2048,s=[None]*size)

    def gate(self, a, b, c):
        key,s = canonical(a,b,c)
        assert key in self.remaining, ('missing or repeated gate',key)
        return s*self.remaining.pop(key)

    def load(self, buf, i, n):
        assert buf in ('x','s') and 0 <= i <= len(self.mem[buf])-n
        v = tuple(self.mem[buf][i:i+n])
        assert None not in v
        return v

    def op(self, fn, args):
        if fn == 'join':
            a,b = args
            assert len(a) == len(b) == 2
            return a+b
        if fn in ('getlo','gethi'):
            a, = args
            assert len(a) == 4
            return a[:2] if fn=='getlo' else a[2:]
        if fn == 'std::fma':
            n,op = 1,'fmadd'
        else:
            m = re.fullmatch(r'_mm(256)?_(\w+)_pd',fn)
            assert m,fn
            n,op = (4 if m[1] else 2),m[2]
        if op == 'permute2f128':
            a,b,imm = args
            assert n == len(a) == len(b) == 4 and imm in (0x20,0x31)
            return a[:2]+b[:2] if imm==0x20 else a[2:]+b[2:]
        assert all(len(v)==n for v in args),fn
        if op in ('unpacklo','unpackhi'):
            a,b = args
            return tuple(x for i in range(int(op=='unpackhi'),n,2) for x in (a[i],b[i]))
        if op == 'xor':
            a,mask = args
            assert all(type(x) is float and x==0 for x in mask)
            return tuple(x if math.copysign(1,m)>0 else -x for x,m in zip(a,mask))
        assert op in ('fmadd','fmsub','fnmadd','fnmsub'),fn
        b,c,a = args
        sa = -1 if op.endswith('sub') else 1
        sb = -1 if op.startswith('fnm') else 1
        self.widths[n] += 1
        return tuple(self.gate(sa*x,sb*y,k) for x,y,k in zip(a,b,c))

    def atom(self):
        tok = self.tokens.pop()
        if tok == '-':
            return tuple(-x for x in self.atom())
        if tok.startswith('0x'):
            if 'p' not in tok:
                return int(tok,16)
            return (float.fromhex(tok),)
        if tok in ('V2','V4'):
            assert self.tokens.pop() == '{'
            elems = self.args('}')
            assert len(elems)==int(tok[1]) and all(len(v)==1 for v in elems)
            return tuple(v[0] for v in elems)
        if tok in ('x','s'):
            assert self.tokens.pop()=='['
            i = int(self.tokens.pop())
            assert self.tokens.pop()==']'
            return self.load(tok,i,1)
        if self.tokens and self.tokens[-1]=='(':
            self.tokens.pop()
            if tok in ('_mm_loadu_pd','_mm256_loadu_pd'):
                buf = self.tokens.pop()
                assert self.tokens.pop()=='+'
                i = int(self.tokens.pop())
                assert self.tokens.pop()==')'
                return self.load(buf,i,2 if tok=='_mm_loadu_pd' else 4)
            return self.op(tok,self.args(')'))
        v = self.local[tok]
        if self.tokens and self.tokens[-1]=='[':
            self.tokens.pop()
            i = int(self.tokens.pop())
            assert self.tokens.pop()==']' and 0 <= i < len(v)
            return (v[i],)
        return v

    def args(self, end):
        args = []
        while True:
            args.append(self.atom())
            sep = self.tokens.pop()
            if sep == end:
                return args
            assert sep==','

    def expression(self, expr):
        words = re.findall(r'0x[\da-f]+\.[\da-f]+p[+-]\d+|0x[\da-f]+|[\w:]+|.',expr)
        self.tokens = words[::-1]
        a = self.atom()
        if self.tokens:
            op = self.tokens.pop()
            assert op in ('+','-')
            b = self.atom()
            assert len(a)==len(b) and not self.tokens
            self.widths[len(a)] += 1
            a = tuple(self.gate(x,y if op=='+' else -y,1.) for x,y in zip(a,b))
        return a

    def statement(self, line):
        m = re.fullmatch(r'constauto(\w+)=(.+);',line)
        if m:
            assert m[1] not in self.local
            self.local[m[1]] = self.expression(m[2])
            return
        m = re.fullmatch(r'([ys])\[(\d+)\]=(.+);',line)
        if m:
            buf,i,expr = m.groups()
            n = 1
        else:
            m = re.fullmatch(r'_mm(256)?_storeu_pd\(([ys])\+(\d+),(.+)\);',line)
            assert m,line
            _,buf,i,expr = m.groups()
            n = 4 if m[1] else 2
        i = int(i)
        value = self.expression(expr)
        assert len(value)==n and all(type(x) is int for x in value)
        assert 0 <= i <= len(self.mem[buf])-n
        if buf == 'y':
            assert self.mem[buf][i:i+n] == [None]*n
        self.mem[buf][i:i+n] = value


def verify(path):
    source = path.read_text()
    lines = [''.join(x.split()) for x in source.splitlines()
             if x.strip() and not x.lstrip().startswith('//')]
    start = next(i for i,x in enumerate(lines) if 'voidb0(' in x)
    pre = ''.join(lines[:start])
    assert 'usingV2=__m128d;usingV4=__m256d;' in pre
    assert 'join(V2a,V2b){return_mm256_insertf128_pd(_mm256_castpd128_pd256(a),b,1);}' in pre
    if 'getlo(' in source or 'gethi(' in source:
        assert 'getlo(V4a){return_mm256_castpd256_pd128(a);}' in pre
        assert 'gethi(V4a){return_mm256_extractf128_pd(a,1);}' in pre
    functions = {}
    i = start
    prefix = r'static__attribute__\(\(noinline\)\)void'
    args = r'constdouble\*__restrictx,double\*__restricty'
    while 'voidcore(' not in lines[i]:
        m = re.fullmatch(prefix+r'([bp]\d+)\('+args+r',double\*__restricts\)\{',lines[i])
        assert m and m[1] not in functions,lines[i]
        end = lines.index('}',i)
        functions[m[1]] = lines[i+1:end]
        i = end+1
    used = set()
    kernels = ('core','interleaved') if any(f.startswith('p') for f in functions) else ('core',)
    for kernel in kernels:
        body = prefix+kernel+r'\('+args+r'\)\{alignas\(64\)doubles\[(\d+)\];'
        m = re.fullmatch(body,lines[i])
        assert m and 0<int(m[1])<65536,lines[i]
        packed = kernel == 'interleaved'
        trace = Trace(int(m[1]),packed)
        stop = lines.index('}',i)
        for call in lines[i+1:stop]:
            m = re.fullmatch(r'([bp]\d+)\(x,y,s\);',call)
            assert m,call
            used.add(m[1])
            trace.local = {}
            for line in functions[m[1]]:
                try:
                    trace.statement(line)
                except Exception as e:
                    raise ValueError(f'{call} {line}') from e
        assert not trace.remaining and trace.outputs == trace.mem['y']
        assert sum(n*m for n,m in trace.widths.items()) == 22240
        layout = 'interleaved' if packed else 'split'
        print(f'Verified {layout} core, 22240 gates, 4262 adds, 17978 FMAs, 2048 outputs.')
        print('Arithmetic statements by lane count',dict(sorted(trace.widths.items())))
        i = stop+1
    assert used == functions.keys()
    if len(kernels)==2:
        # Do not allow the dispatcher to bypass either of the traced kernels.
        assert ''.join(lines[i:]) == (
            'staticvoidtransform(constdouble*__restrictx,double*__restricty,boolpacked){'
            'if(packed)interleaved(x,y);elsecore(x,y);}};}')


if __name__=='__main__':
    verify(Path(sys.argv[1]) if len(sys.argv)>1 else HERE/'exact_avx.hpp')
