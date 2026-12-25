"""Render saved MD positions every 5 ps. Python, NumPy, Pillow, FFmpeg."""
from PIL import Image, ImageDraw, ImageFont
import numpy as np,subprocess
from pathlib import Path
from itertools import islice
colors=['','#8497ac','#f4f8ff','#ed605b','#f7cc43','#af93fa']
radii=[0,0.44,0.28,0.4,0.53,0.53]
S=2; W=1100; H=760
def font(size,bold=False):
    return ImageFont.truetype('DejaVuSans'+('-Bold' if bold else '')+'.ttf',size*S)
title=font(25,True);reg=font(17);small=font(15);counter=font(23,True)
lines=Path('small_bearing_groups.lmp').read_text().splitlines()
edges=np.array([list(map(int,l.split('#')[0].split()[2:])) for l in lines[lines.index('Bonds')+1:lines.index('Angles')] if l.strip()])-1
anchors={94,95,118,119,148,149}
motor=set(range(37,43))|set(range(49,55))
sprites={}
def ball(t,r):
    if (t,r) in sprites:return sprites[t,r]
    y,x=np.mgrid[-r:r+1,-r:r+1]/r
    z=np.sqrt(np.maximum(0,1-x*x-y*y))
    col=np.array(list(bytes.fromhex(colors[t][1:])))
    a=np.clip(-.42*x-.48*y+.76*z,0,1)
    rgb=col*(.38+.65*a[:,:,None])+65*(a**18)[:,:,None]
    img=Image.fromarray(np.dstack([np.clip(rgb,0,255),255*(x*x+y*y<=1)]).astype('uint8'))
    sprites[t,r]=img
    return img
def view(pos,typ,cx,cy,scale,tilt):
    xyz=pos-[-2.35016666666667,-.178666666666667,.0000833333333]
    c,s=np.cos(tilt),np.sin(tilt)
    u,v,w=xyz.T
    pts=np.column_stack((cx+scale*u,cy-scale*(v*c+w*s),w*c-v*s))*S
    jobs=[(z,0,i) for i,z in enumerate(pts[:,2])]
    for i,j in edges:
        x,y,z=pts[i];a,b,h=pts[j]
        jobs.append((min(z,h)-.01,1,(x,y,a,b)))
    for depth,line,item in sorted(jobs,key=lambda j:j[0]):
        if line:
            draw.line(item,fill='#718398',width=int(scale*S*.17))
        else:
            i=item;x,y=map(round,pts[i,:2]);t=typ[i];r=round(radii[t]*scale*S)
            if i+1 in anchors or i+1 in motor:
                col='#ff9672' if i+1 in anchors else '#38e9de'
                draw.ellipse((x-r-4,y-r-4,x+r+4,y+r+4),fill=col)
            im=ball(t,r);img.paste(im,(x-r,y-r),im)
    if tilt==0:
        x,y=pts[36,:2]
        draw.line((cx*S,cy*S,x,y),fill='#38e9de',width=3*S)
        draw.ellipse((x-5*S,y-5*S,x+5*S,y+5*S),fill='#38e9de')
def text(x,y,s,f=reg,col='#edf2fa'):
    draw.text((x*S,y*S),s,font=f,fill=col)
if __name__=='__main__':
    import sys
    check='--sample' in sys.argv
    if not check:
        cmd=['ffmpeg','-loglevel','error','-y','-f','rawvideo','-pix_fmt','rgb24','-s',f'{W}x{H}','-r','30','-i','-','-c:v','libx264','-threads','2','-preset','fast','-crf','17','-pix_fmt','yuv420p','-movflags','+faststart','bearing.mp4']
        pipe=subprocess.Popen(cmd,stdin=subprocess.PIPE)
    with open('bearing.lammpstrj') as tr:
        for k in range(2001):
            header=list(islice(tr,9));rows=list(islice(tr,206))
            if k%5:continue
            assert int(header[1])==1000*k
            data=np.loadtxt(rows);typ=data[:,1].astype(int);pos=data[:,2:]
            img=Image.new('RGB',(W*S,H*S),'#0b1522');draw=ImageDraw.Draw(img)
            text(32,24,'ND2   /   Molecular bearing',title)
            text(32,64,'1 GHz    ·    +Z drive    ·    206 atoms',reg,'#a0b2c9')
            text(740,29,f'{k/1000:5.3f} ns     {k*.36:6.1f}°',counter,'#38e9de')
            draw.line((32*S,105*S,1068*S,105*S),fill='#324255',width=S)
            draw.line((32*S,105*S,(32+1036*k/2000)*S,105*S),fill='#38e9de',width=3*S)
            text(32,129,'Axial view   /   view from +Z',small,'#a0b2c9')
            text(605,129,'Oblique view',small,'#a0b2c9')
            view(pos,typ,297,416,26,0)
            view(pos,typ,821,416,24,1.02)
            for j,name in enumerate(['C','H','O','S','Si']):
                x=34+j*75
                draw.ellipse((x*S,702*S,(x+14)*S,716*S),fill=colors[j+1])
                text(x+22,697,name)
            text(465,697,'Motor rings  ·  pointer to atom 37',reg,'#38e9de')
            text(842,697,'Fixed anchors',reg,'#ff9672')
            frame=img.resize((W,H),Image.Resampling.LANCZOS)
            if check:
                frame.resize((550,380)).save('/tmp/preview.png');break
            pipe.stdin.write(frame.tobytes())
    if not check:
        pipe.stdin.close();assert pipe.wait()==0
