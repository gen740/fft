"""Verify source schedules, stored assembly counts, hashes and timing archives."""
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

here = Path(__file__).resolve().parent
strict = here/'strict'


def match(expected, script, *args):
    got = subprocess.check_output([sys.executable,'-B',script,*args],cwd=here)
    assert expected.read_bytes()==got, expected
    print('Matched',expected.name)


def main():
    if not __debug__:
        raise SystemExit('enable assertions')
    match(here/'scheduled.hpp','schedule.py')
    for kernel in ('../exact_avx.hpp','scheduled.hpp'):
        subprocess.run([sys.executable,'-B','../verify.py',kernel],cwd=here,check=True)
    for folder in (strict,here/'auto'):
        match(folder/'pooled.csv','report.py',folder)
    with TemporaryDirectory() as tmp:
        asm = Path(tmp)/'kernels.s'
        data = gzip.decompress((strict/'kernels.s.gz').read_bytes())
        meta = json.loads((strict/'run1/build.json').read_text())
        assert hashlib.sha256(data).hexdigest()==meta['assembly_sha256']
        asm.write_bytes(data)
        match(strict/'registers.csv','registers.py',asm,'--strict')
        # ELF function byte sizes require an assembler. Check all other fields
        # on any host directly from the preserved assembly.
        csv = subprocess.check_output([sys.executable,'-B','metrics.py',asm],cwd=here)
        saved = (strict/'metrics.csv').read_bytes().splitlines()
        assert saved[0].endswith(b',text_bytes')
        assert csv.splitlines()==[line.rsplit(b',',1)[0] for line in saved]
        print('Matched strict assembly, register use and instruction counts')


if __name__=='__main__':
    main()
