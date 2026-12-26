from screen import build
if __name__=="__main__":
    for state in ('0,1,1','1,1,1','0,0,1'):
        build('layout'+state.replace(',',''),[f'8,8,16,{state},{layout}' for layout in range(16)],61701)
