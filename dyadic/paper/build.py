"""Compile the paper twice, then draw the running heads and dyadic witness."""
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import os, shutil
import reportlab
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from pypdf import PdfReader, PdfWriter

here=Path(__file__).resolve().parent
for face,fn in [('Name','Vera.ttf'),('Bold','VeraBd.ttf')]:
    pdfmetrics.registerFont(TTFont(face,str(Path(reportlab.__file__).parent/'fonts'/fn)))
ink=HexColor('#172F42')
muted=HexColor('#496173')
sea=HexColor('#00665F')
grey=HexColor('#BDD0D0')
brick=HexColor('#924329')

def label(c,x,y,s,size=8,face='Name',color=ink,align='left'):
    c.setFillColor(color)
    c.setFont(face,size)
    {'left':c.drawString,'center':c.drawCentredString,'right':c.drawRightString}[align](x,y,s)

def line(c,x,y,u,v,color=grey,size=.6):
    c.setStrokeColor(color)
    c.setLineWidth(size)
    c.line(x,y,u,v)

def draw_path(c,m,width):
    left,right=m+26,width-m-26
    y=143
    c.setFillColor(HexColor('#F1F6F6'))
    c.roundRect(m,101,width-2*m,201,4,fill=1,stroke=0)
    blue=HexColor('#356489')
    def x(i):return left+i*(right-left)/8
    def arch(i,j,h,col):
        a,b=x(i),x(j)
        c.setStrokeColor(col)
        c.setLineWidth(1.35)
        c.bezier(a,y,a+0.22*(b-a),y+4*h/3,b-0.22*(b-a),y+4*h/3,b,y)
    for i in range(8):arch(i,i+1,24,sea)
    for i in range(0,8,2):arch(i,i+2,53,blue)
    for i in range(0,8,4):arch(i,i+4,83,brick)
    c.setDash(4,3)
    arch(0,8,117,brick)
    c.setDash()
    for i,v in enumerate([0,2,4,2,8,2,4,2,0]):
        c.setFillColor(ink if i not in (0,8) else brick)
        c.circle(x(i),y,10.5,stroke=0,fill=1)
        label(c,x(i),y-3.2,str(v),9.5,'Bold',HexColor('#FFFFFF'),'center')
        label(c,x(i),y-25,'v'+str(i),8.3,'Name',muted,'center')
    for dx,desc,col in [(0,'mod 4',sea),(80,'mod 8',blue),(158,'mod 16',brick),(250,'closing edge, mod 16',brick)]:
        if dx==250:c.setDash(4,3)
        line(c,left+dx-6,283,left+dx+13,283,col,1.35)
        c.setDash()
        label(c,left+dx+19,280,desc,8.4,'Name',ink)
    label(c,width/2,242,'Equal endpoints',8.1,'Bold',brick,'center')

def mixed_diagram(c,m,width):
    c.setFillColor(HexColor('#F1F6F6'))
    c.roundRect(m,99,width-2*m,180,4,fill=1,stroke=0)
    label(c,m+14,259,'Example   /   One residue 58 mod 72, with cutoff 12',9.7,'Bold',ink)
    label(c,m+14,240,'Each active cell shows s and the residue of 58 modulo s.',8.4,'Name',muted)
    dx=(width-2*m-62)/4
    for i in range(4):
        x=m+52+dx*i
        label(c,x+dx/2,219,str(2**i),8.4,'Bold',sea,'center')
        for j in range(3):
            y=187-30*j
            z=2**i*3**j
            if not i:label(c,m+28,y+8,str(3**j),8.4,'Bold',sea,'center')
            enabled=1<z<=12
            c.setFillColor(HexColor('#CEE8E2' if enabled else '#E5EBEA'))
            c.roundRect(x+2,y,dx-4,24,3,stroke=0,fill=1)
            if z==1:txt='base'
            elif z>12:txt='omitted'
            else:txt=f'{z}   /   {58%z}'
            label(c,x+dx/2,y+8,txt,8.3,'Bold' if enabled else 'Name',ink if enabled else muted,'center')
    label(c,m+14,110,'Columns index powers of 2. Rows index powers of 3.',8.1,'Name',muted)

def decorate(source,destination,zh=False,companion=False):
    reader=PdfReader(source)
    writer=PdfWriter()
    writer.clone_document_from_reader(reader)
    n=len(reader.pages)
    if n!=(15 if companion=="obstruction" else 12 if zh else 9 if companion else 17):raise ValueError("The layout changed. Check the placement of the illustration.")
    for i,page in enumerate(writer.pages,1):
        width,height=map(float,(page.mediabox.width,page.mediabox.height))
        m=27*72/25.4
        buf=BytesIO()
        c=Canvas(buf,pagesize=(width,height),invariant=1,initialFontName="Name")
        line(c,m,height-49,width-m,height-49)
        line(c,m,height-49,m+28,height-49,sea,1.5)
        label(c,m,height-38,'C90   /   DISTINCT COVERING SYSTEMS',7.4,'Bold',sea)
        label(c,width-m,height-38,('Integral labels' if companion=='obstruction' else 'Binary concentration') if companion else 'Dyadic balance',8,'Name',muted,'right')
        line(c,m,47,width-m,47)
        label(c,m,30,'Taiheng Zhou',8,'Bold',ink)
        label(c,m+76,30,'Research draft   /   Computer-assisted argument',7.7,'Name',muted)
        label(c,width-m,30,f'{i}   /   {n}',8,'Name',muted,'right')
        if companion=="dispersion" and i==7:mixed_diagram(c,m,width)
        if not companion and i==(2 if zh else 7):
            if zh:c.translate(0,347)
            draw_path(c,m,width)
        c.save()
        buf.seek(0)
        page.merge_page(PdfReader(buf).pages[0])
    with destination.open("wb") as out:writer.write(out)

def build(name):
    with TemporaryDirectory(prefix='c90-paper-') as temp:
        d=Path(temp)
        source=name+'.tex'
        shutil.copyfile(here/source,d/source)
        env=dict(os.environ,SOURCE_DATE_EPOCH="1797897600",TZ="UTC")
        for _ in range(2):
            run(['xelatex','-halt-on-error','-interaction=nonstopmode',source],
                cwd=d,env=env,check=True)
        log=(d/(name+'.log')).read_text(errors='replace')
        if any(x in log for x in ('Overfull','Missing character','Undefined control sequence','There were undefined references')):
            raise ValueError('Check the LaTeX log before release')
        decorate(d/(name+'.pdf'),here/(name+'.pdf'),name=='guide',name if name in ('obstruction','dispersion') else False)

if __name__=='__main__':
    import sys
    for name in (sys.argv[1:] or ['dyadic','guide','obstruction','dispersion']):
        if name not in ('dyadic','guide','obstruction','dispersion'): raise ValueError('unknown document')
        build(name)


