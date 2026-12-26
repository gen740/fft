"""Regenerate the header and check the compiled result against the original wire list."""
import sys,subprocess,tempfile,os
from pathlib import Path
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
from bench_native import program
if __name__=='__main__':
    if not __debug__:raise SystemExit('assertions required')
    expected=subprocess.check_output([sys.executable,'-B',HERE/'lower.py'])
    assert (HERE/'exact.hpp').read_bytes()==expected
    out,ops=program(10)
    text=''.join(f'{a} {b} {c.hex()}\n' for a,b,c in ops)
    text+=' '.join(str(w) for w in sorted(out,key=out.get))
    with tempfile.TemporaryDirectory() as d:
        exe=Path(d)/'oracle'
        subprocess.run([os.getenv('CXX','clang++'),'-std=c++20','-mcpu=native','-O3','-ffp-contract=off',
                        HERE/'oracle.cpp','-o',exe],check=True)
        subprocess.run([exe],input=text,text=True,check=True)
