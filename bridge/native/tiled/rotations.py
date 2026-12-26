import sys
from screen import build
if __name__=="__main__":
    force='--no-inline' not in sys.argv[1:]
    for state in ('0,1,1','1,1,1','0,0,1'):
        build(('inline' if force else 'rotation')+state.replace(',',''),
              [f'8,8,16,{state},3,{a},{b}' for a in range(4) for b in range(4)],
              61701,force_inline=force)
