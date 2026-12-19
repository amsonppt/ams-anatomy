"""Label frames with the cardiac phase and encode looping 60 fps MP4s (no upscaling).
usage: python ams_heart_encode_v006.py <frames_dir> <prefix> <stretch> <loops> <label 0/1> <title> <out.mp4>"""
import sys, os, glob, subprocess, tempfile, shutil
from PIL import Image, ImageDraw, ImageFont
PHASES=[("Atrial systole",0,100),("Isovolumetric contraction",100,150),("Rapid ejection",150,270),
        ("Reduced ejection",270,420),("Isovolumetric relaxation",420,500),("Rapid filling",500,620),
        ("Diastasis (reduced filling)",620,800)]
EVENTS={100:"S1: mitral and tricuspid valves close",150:"Aortic and pulmonary valves open",
        420:"S2: aortic and pulmonary valves close",500:"Mitral and tricuspid valves open"}
d,prefix,stretch,loops,label,title,out=sys.argv[1:8]; stretch=float(stretch); loops=int(loops); label=int(label)
files=sorted(glob.glob(os.path.join(d,prefix+'_*.png')))
assert files, 'no frames'
F='/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf'
tmp=tempfile.mkdtemp()
n=len(files)
for i,f in enumerate(files):
    im=Image.open(f).convert('RGB')
    if label and im.size[0]==im.size[1]:
        # square section frames: add a plain strip under the picture for the label (no rescaling)
        bg=im.getpixel((5,im.size[1]-5)); W0,H0=im.size
        c=Image.new('RGB',(W0,H0+180),bg); c.paste(im,(0,0)); im=c
    if label:
        W,H=im.size; s=min(W,H)/1080
        ms=(i/stretch)*1000/60.0
        ph=[p for p in PHASES if p[1]<=ms<p[2]][0][0]
        ev=[t for t in EVENTS if abs(ms-t)<=40]
        dr=ImageDraw.Draw(im,'RGBA')
        f1=ImageFont.truetype(F,int(34*s)); f2=ImageFont.truetype(F,int(24*s))
        x=int(40*s); y=H-int(150*s)
        dr.rounded_rectangle((x-int(16*s),y-int(14*s),x+int(620*s),H-int(30*s)),radius=int(12*s),fill=(0,0,0,140))
        dr.text((x,y),ph,font=f1,fill=(255,255,255))
        dr.text((x,y+int(48*s)),f"{ms:.0f} ms of 800  |  75 BPM"+("" if stretch==1 else f"  |  {stretch:g}x slower"),font=f2,fill=(210,210,210))
        if ev: dr.text((x,y-int(46*s)),EVENTS[ev[0]],font=f2,fill=(255,214,120))
        if title: dr.text((x,int(30*s)),title,font=f2,fill=(230,230,230))
        # cycle bar
        bx0,bx1,by=x,x+int(580*s),H-int(46*s)
        dr.line((bx0,by,bx1,by),fill=(120,120,120),width=max(2,int(3*s)))
        px=bx0+(bx1-bx0)*ms/800; dr.ellipse((px-6*s,by-6*s,px+6*s,by+6*s),fill=(255,80,80))
    im.save(os.path.join(tmp,f'{i:05d}.png'))
lst=os.path.join(tmp,'list.txt')
with open(lst,'w') as fh:
    for _ in range(loops):
        for i in range(n): fh.write(f"file '{tmp}/{i:05d}.png'\nduration {1/60:.10f}\n")
subprocess.run(['ffmpeg','-y','-loglevel','error','-f','concat','-safe','0','-i',lst,'-r','60','-frames:v',str(n*loops),'-c:v','libx264',
                '-pix_fmt','yuv420p','-crf','16','-preset','slow','-movflags','+faststart',out],check=True)
shutil.rmtree(tmp); print('wrote',out,n*loops,'frames',n*loops/60,'s')
