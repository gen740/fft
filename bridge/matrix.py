"""Second verifier, independent even of the recursive specification."""
from pathlib import Path
import gzip, sys, io
from recursive.cyclotomic import check
from run import circuit
if not __debug__:raise SystemExit('assertions needed')
print('n,flaps,fma,flops,constants,coefficients')
for m in map(int,sys.argv[1:]):
    file=Path(__file__).resolve().parent/f'results/{1<<m}.slp.gz'
    if file.exists():
        with gzip.open(file,'rt') as f:row=check(f)
    else:
        f=io.StringIO()
        circuit(m,f,False)
        f.seek(0)
        row=check(f)
    print(*row,sep=',',flush=True)
