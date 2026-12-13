"""Regenerate the vector figure from per-event photometry and block fits."""
from pathlib import Path
import numpy as np
def draw(samples,stats,intercept,slope,period):
    svg=['<svg xmlns="http://www.w3.org/2000/svg" width="1120" height="810" viewBox="0 0 1120 810" role="img" aria-label="Kepler and TESS primary and secondary eclipse stacks and time offsets"><rect width="1120" height="810" fill="white"/>']
    put=svg.append
    ink='#19324b'
    blue='#076f80'
    orange='#b7461c'
    missions=['#233e63','#7541a0']
    grid='#dae2e8'
    def text(x,y,s,size=15,color=ink,weight=400,anchor='start'):
        put(f'<text x="{x}" y="{y}" font-family="DejaVu Sans, sans-serif" font-size="{size}" fill="{color}" font-weight="{weight}" text-anchor="{anchor}">{s}</text>')
    def line(x,y,X,Y,c=grid,w=1,d=''):
        put(f'<line x1="{x}" y1="{y}" x2="{X}" y2="{Y}" stroke="{c}" stroke-width="{w}" {d}/>')
    def dot(x,y,c,r=3.1):
        put(f'<circle cx="{x:.3f}" cy="{y:.3f}" r="{r}" fill="{c}"/>')
    text(54,44,'KIC 11607199   /   Eclipse timing in the KOI-983 aperture',26,ink,700)
    text(54,75,'Kepler quarters 0–17 and nine TESS sectors    •    Upper profiles show primary in teal and secondary in rust',16)
    for row,mission in enumerate('KT'):
        for j in [0,1]:
            left=88+j*527
            top=134+row*225
            key=mission+str(j)
            col=[blue,orange][j]
            title=('Kepler' if not row else 'TESS')+[' primary',' secondary'][j]
            text(left,top-17,title+'    /    '+str(stats[key]['sign'][1])+' events',16,col,700)
            X=lambda u:left+(u+3)*73
            Y=lambda d:top+145*(d+.28)/1.96 if not row else top+145*(d+6)/17
            for tick in ([0,.5,1,1.5] if not row else [-4,0,4,8]):
                line(left,Y(tick),left+438,Y(tick))
                text(left-10,Y(tick)+5,str(tick),13,ink,400,'end')
            line(X(0),top,X(0),top+145,'#748796',1,'stroke-dasharray="5 4"')
            for tick in range(-3,4):text(X(tick),top+164,str(tick),13,ink,400,'middle')
            z,d,n=np.array(samples[key]).T
            z-=(intercept+slope*(n+.5*j))/60 + .003*j*period*24
            points=[]
            for center in np.arange(-2.925,3,.15):
                vals=d[abs(z-center)<.075]
                if len(vals)<4:continue
                lo,mid,hi=np.percentile(vals,[25,50,75])
                x=X(center)
                line(x,Y(lo),x,Y(hi),col,1.15)
                dot(x,Y(mid),col)
                points.append(f'{x:.2f},{Y(mid):.2f}')
            put(f'<polyline fill="none" stroke="{col}" stroke-width="1.4" points="{" ".join(points)}"/>')
            line(left,top+145,left+438,top+145,ink)
            if j==0:
                unit=['Relative loss','Loss (ppt)'][row]
                put(f'<text transform="translate(30,{top+75}) rotate(-90)" font-family="DejaVu Sans" font-size="14" text-anchor="middle" fill="{ink}">{unit}</text>')
    text(560,558,'Hours from the fitted Kepler primary or exact half-period prediction',16,ink,400,'middle')
    line(54,578,1066,578)
    text(54,611,'Secondary displacement from half an orbit  /  minutes',17,ink,700)
    for j,m in enumerate('KT'):
        a,b=[np.array(stats[m+str(k)]['blocks']) for k in (0,1)]
        lag=b[:,2]-a[:,2]-.003*period*1440
        x=lambda d:260+19*(d+36)
        y=652+j*48
        text(54,y+4,['Kepler quarters','TESS sectors'][j],15,missions[j],700)
        line(x(-36),y,x(5),y)
        for i,d in enumerate(lag):dot(x(d),y+(i%5-2)*4,missions[j],3.7)
    for u in [-35,-30,-25,-20,-15,-10,-5,0,5]:
        line(x(u),719,x(u),724,ink)
        text(x(u),743,'+5' if u==5 else str(u),13,ink,400,'middle')
    line(x(0),630,x(0),719,ink,1,'stroke-dasharray="4 4"')
    text(54,774,'Points above show bin medians with interquartile ranges. Kepler profiles use each eclipse type’s quarterly scale.',14)
    text(54,796,'Lower points show individual block fits with vertical jitter. TESS apertures include the brighter pulsator.',14)
    put('</svg>')
    Path(__file__).with_name('eclipses.svg').write_text('\n'.join(svg)+'\n')
