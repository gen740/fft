from screen import build
if __name__=="__main__":
    for state in ('0,1,1','1,1,1'):
        build('scaled'+state.replace(',',''),[f'8,8,16,{state},{layout},{a},{b}' for a in (0,4) for b in (0,4) for layout in (0,3,7,15)],61701)
